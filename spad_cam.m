classdef spad_cam < handle
    %SPAD_CAM class to control SPAD512 camera from PiImaging
    %   Documentation of camera and commands here: https://piimaging.com/doc-cspad
    %

    properties

        % Initial camera settings
        host;       % Should be 'localhost' or '127.0.0.1'
        port;       % Defined in settings in CSPAD software
        connection; % Object used to send commands to SPAD interface server

        cleanupObj; % Initialized in the constructor, where obj is available.
        default_timeout_seconds = 10;  % How long to wait for server response

        msg;        % Byte-wise message response from server
        msgstr;     % Decoded text of msg
        verbose = false; % If you want to print all return messages or not
        frame_cap = 100000; % Set a maximum frame cap to send for a single acquisition

        % Measurement Settings
        save_path;                      % Where data will be saved. In 'save_path/data/intensity_images/acqXXXXX'
        fan_speed = 1;                  % Fan speed, 0 = off, 1 = on.
        bits = 1;                       % Bit depth of images, either 1,4,6,7,8,9,10,11,12
        measurement_time = 1;           % Frame exposure time. For 1 bit, it is in micro-seconds, for other, in milliseconds
        frames = 10000;                 % Number of frames to capture
        frame_trigger = 0;              % If you are using an external trigger
        overlap = 0;                    % If you want to overlap exposure and readout
        sparse = 0;                     % If you want to save data in sparse format. Only available for 1-bit mode
        stream = 0;                     % If you want to stream the data directly to the tcp connection (1) or save to disk (0)
        image_width = '';               % *OPTIONAL* Define the image width, from 1 to 512. If not defined, the camera captures the entire frame (512x512)
        image_width_prev = '';          % Stores image width defined in previous capture
        additional_trigger_delay = '';  % *OPTIONAL* Define a delay between frame trigger and exposure opening

        % Data reading/analysis
        hot_pixels = [];                % Sensor calibration: 1 = good, 0 = hot. [] keeps all pixels.

        pixel_base = 0;                 % Sparse pixel IDs are zero-based

        latest_intensity = [];          % Storing the latest batch of data, loaded and summed into one image
        im_mask = [];                   % Selection in 512-by-512 sensor coordinates. [] disables it.
    end

    properties (Dependent, SetAccess = private)
        im_size
        im_size_prev
        frame_separator uint32
        hot_pixels_lin                  % Sensor keep mask in row-major stream order (computed).
        keep_mask                       % Combined logical keep mask in image coordinates (computed).
        keep_vec                        % Combined keep mask in row-major stream order (computed).
    end


    methods(Static)

        function filenames = listFilenames_fast(folderPath)
            %LISTFILENAMES_FAST Return sorted filenames in a folder, excluding subfolders.

            folderPath = char(folderPath);

            d = dir(folderPath);
            d = d(~[d.isdir]);

            [~, order] = sort({d.name});
            d = d(order);

            filenames = {d.name};
        end

        function keepVec = make_keep_mask_fast(hot_pixels_lin, im_size, pixelOrder)
            %MAKE_KEEP_MASK_FAST Convert hot-pixel input into a keep mask.
            %
            % hot_pixels_lin supports:
            %   []                         -> keep all pixels
            %   image-sized mask           -> 1 keep, 0 discard
            %   vector of length prod(...) -> keep mask in the chosen pixel order
            %   shorter vector             -> MATLAB linear indices to discard
            %
            % pixelOrder:
            %   'row-major' -> stream order matching original packed-bit reader
            %   'matlab'    -> MATLAB column-major image linear order

            im_size = im_size(:).';
            nPix = prod(im_size);

            if nargin < 3 || isempty(pixelOrder)
                pixelOrder = 'row-major';
            end

            pixelOrder = spad_cam.normalize_pixel_order_fast(pixelOrder);

            if isempty(hot_pixels_lin)
                keepVec = true(nPix, 1);
                return;
            end

            if isequal(size(hot_pixels_lin), im_size)
                keepImage = hot_pixels_lin ~= 0;

                switch pixelOrder
                    case 'row-major'
                        keepVec = reshape(keepImage.', [], 1);
                    case 'matlab'
                        keepVec = keepImage(:);
                end

                return;
            end

            if numel(hot_pixels_lin) == nPix
                keepVec = hot_pixels_lin(:) ~= 0;
                return;
            end

            badIdx = double(hot_pixels_lin(:));

            bad = badIdx < 1 | badIdx > nPix | badIdx ~= floor(badIdx);
            if any(bad)
                error('hot_pixels_lin contains invalid MATLAB linear indices.');
            end

            keepImage = true(im_size);
            keepImage(badIdx) = false;

            switch pixelOrder
                case 'row-major'
                    keepVec = reshape(keepImage.', [], 1);
                case 'matlab'
                    keepVec = keepImage(:);
            end
        end

        function pixelOrder = normalize_pixel_order_fast(pixelOrder)
            %NORMALIZE_PIXEL_ORDER_FAST Normalize pixel-order option.

            key = lower(strtrim(char(pixelOrder)));
            key = strrep(key, '_', '-');
            key = strrep(key, ' ', '-');

            switch key
                case {'row-major', 'rowmajor', 'stream', 'c', 'corder', 'c-order'}
                    pixelOrder = 'row-major';

                case {'matlab', 'column-major', 'columnmajor', 'col-major', 'column', 'fortran'}
                    pixelOrder = 'matlab';

                otherwise
                    error('Unknown PixelOrder: %s', char(pixelOrder));
            end
        end

        function threshold = sparse_separator_threshold_fast()
            %SPARSE_SEPARATOR_THRESHOLD_FAST Get sparse frame separator threshold.

            if ~isempty(opts.separatorThreshold)
                threshold = opts.separatorThreshold;
                return;
            end

            if opts.pixelBase == 0
                threshold = nPix;
            else
                threshold = nPix + 1;
            end
        end

        function [isHeader, waitingForHeader] = mark_sparse_count_headers_fast(isMarker, waitingForHeader)
            %MARK_SPARSE_COUNT_HEADERS_FAST Mark count-header words in sparse streams.
            %
            % Frame format assumed:
            %   countHeader, pixelID, pixelID, ..., separator, countHeader, ...
            %
            % A count header is the first non-separator value:
            %   - at the beginning of the file, or
            %   - immediately after a separator value.

            isMarker = isMarker(:);
            isHeader = false(size(isMarker));

            if isempty(isMarker)
                return;
            end

            isNonMarker = ~isMarker;

            % If the previous chunk ended with a separator, or this is the start
            % of the file, the first non-marker in this chunk is a frame header.
            if waitingForHeader && isNonMarker(1)
                isHeader(1) = true;
            end

            % Within this chunk, any non-marker immediately after a marker is a header.
            if numel(isMarker) > 1
                isHeader(2:end) = isNonMarker(2:end) & isMarker(1:end-1);
            end

            % If this chunk ends with a marker, the next chunk starts waiting for
            % a frame header. If it ends with a non-marker, we are inside a frame.
            waitingForHeader = isMarker(end);
        end
    end
    methods

        %% Basic camera operation
        function obj = spad_cam(host,port)
            %SPAD_CAM Construct an instance of this class
            %   Detailed explanation goes here
            obj.host = host;
            obj.port = port;
            obj.connection = tcpclient(obj.host, obj.port, ...
                'Timeout', 30, ...
                'ConnectTimeout', 10, ...
                'EnableTransferDelay', false);
            obj.cleanupObj = onCleanup(@() obj.clearTcpClient());
            obj.readResponse;
            disp(obj.msgstr);

            obj.setFanSpeed;

        end

        function clearTcpClient(obj)
            % Delete the TCP client when the script finishes or encounters an error.
            if ~isempty(obj.connection) && isvalid(obj.connection)
                delete(obj.connection);
            end
        end

        function sendCommand(obj, command)
            %
            %   Function to send commands to SPAD camera.
            %
            %   command is a string composed of an initial character/word
            %   defining the specific command, followed by any parameters
            %   to go with that command.
            %
            %   See docs for more details on commands and command
            %   structure: https://piimaging.com/doc-cspad


            % Append an actual newline byte.
            %
            % Using 'S,2\n' directly in a MATLAB character vector would normally
            % send the two literal characters "\" and "n". sprintf converts \n
            % into an actual newline character.
            command = uint8(char(command));
            data = uint8(sprintf('%s\n', command));

            write(obj.connection, data, 'uint8');
        end

        function readResponse(obj)
            % Wait for the first response byte.

            timeoutSeconds = obj.default_timeout_seconds;

            startTime = tic;
            while obj.connection.NumBytesAvailable == 0
                if toc(startTime) > timeoutSeconds
                    error('TCP:ResponseTimeout', ...
                        'No server response was received within %.1f seconds.', ...
                        timeoutSeconds);
                end

                pause(0.05);
            end

            % Wait briefly for the rest of the response to arrive. This avoids
            % reading only the first TCP packet of a multi-packet message.
            previousCount = -1;
            stableChecks = 0;

            while stableChecks < 3
                currentCount = obj.connection.NumBytesAvailable;

                if currentCount == previousCount
                    stableChecks = stableChecks + 1;
                else
                    stableChecks = 0;
                    previousCount = currentCount;
                end

                pause(0.05);
            end

            % Read all currently available bytes.
            obj.msg = read(obj.connection, obj.connection.NumBytesAvailable, 'uint8');

            % Convert bytes to MATLAB text.
            obj.msgstr = native2unicode(obj.msg, 'UTF-8');

            % Remove trailing CR/LF characters from the displayed response.
            obj.msgstr = strtrim(obj.msgstr);
        end

        function setFanSpeed(obj,varargin)
            if length(varargin)>0
                obj.fan_speed = varargin{1};
            end
            fan_string = ['S,' num2str(obj.fan_speed)];
            obj.sendCommand(fan_string);
            obj.readResponse;
            disp(obj.msgstr);
        end

        function setSaveFolder(obj,save_path)
            obj.save_path = save_path;
            change_path_string = ['D,' obj.save_path];

            obj.sendCommand(change_path_string);
            obj.readResponse;

            disp('Set saving folder to: ')
            disp(obj.msgstr);
        end

        function imageAcquisitionSingle(obj,n_frames)
            measurement_string = ['I,' ...
                num2str(obj.bits) ',' ...
                num2str(obj.measurement_time) ',' ...
                num2str(n_frames) ',' ...
                num2str(obj.frame_trigger) ',' ...
                num2str(obj.overlap) ',' ...
                num2str(obj.sparse) ',' ...
                num2str(obj.stream) ',' ...
                num2str(obj.image_width) ',' ...
                num2str(obj.additional_trigger_delay)
                ];

            disp('Sending acquisition...')
            obj.sendCommand(uint8(char(measurement_string)))
            obj.readResponse();

            disp('Finished acquisition.')

            if obj.verbose
                disp('Return message: ')
                disp(obj.msgstr);
            end

            obj.image_width_prev = obj.image_width;

        end

        function imageAcquisition(obj)
            % Take care of when the number of desired frames is greater
            % than the maximum that the camera can capture with one command
            % (130,000)

            if obj.frames<=obj.frame_cap
                obj.imageAcquisitionSingle(obj.frames)
            else

                n_sets = ceil(obj.frames/obj.frame_cap);

                disp(['Number of frames too large. Splitting into multiple acquisitions. Number of acquisitions = ' num2str(n_sets)])
                frames_captured = 0;

                for set = 1:n_sets
                    disp([' ______ Acqusition ' num2str(set) ' of ' num2str(n_sets) ' ______ '])
                    if set<n_sets
                        n_frames = obj.frame_cap;
                    else
                        n_frames = obj.frames-frames_captured;
                    end
                    obj.imageAcquisitionSingle(n_frames)
                    frames_captured = frames_captured+n_frames;
                    pause(2)
                end
            end

            obj.image_width_prev = obj.image_width;
        end

        %% Basic data reading

        function clearDirectory(obj)
            try
                rmdir(obj.save_path,'s');
                if obj.verbose
                    disp(['Cleared working directory: ' obj.save_path])
                end
            catch ME
                disp('Could not clear current directory. Error message:')
                rethrow(ME)
            end
        end

        function prepHotpixels(obj,hot_pixels)
            % Store the sensor calibration independently of the image mask.
            % 1 = good, 0 = hot; pass [] to remove the calibration.
            % Cropping and stream ordering are computed by hot_pixels_lin.
            validateattributes(hot_pixels, {'numeric', 'logical'}, ...
                {'2d', 'real', 'finite', 'nonsparse'}, mfilename, 'hot_pixels');
            obj.hot_pixels = logical(hot_pixels);
        end

        function readData(obj,data_folder)
            % General function to read saved data
        end

        function readDense(obj)
            % Function to read dense-encoded frame data

        end

        function [frames, nFrames] = read_sparse_frames_fast(obj, filename, use_image_mask)
            %READ_SPARSE_FRAMES_FAST Read sparse photon files into a logical frame array.
            % Format: uint32 little-endian, zero-based row-major pixel IDs.
            % Each frame: count1, pixels1, count2, pixels2, separator.
            % use_image_mask = true (default): sensor calibration AND im_mask.
            % use_image_mask = false: sensor calibration only.
            % Image dimensions and calibration are taken from the object.
            if nargin < 2 || isempty(filename)
                filename = fullfile(obj.save_path, 'data', 'intensity_images', ...
                    'acq00000', 'RAW00000.bin');
            end
            if nargin < 3 || isempty(use_image_mask)
                use_image_mask = true;
            end
            validateattributes(use_image_mask, {'logical', 'numeric'}, ...
                {'scalar', 'binary'}, mfilename, 'use_image_mask');

            if use_image_mask
                keepVec = obj.keep_vec;
            else
                keepVec = obj.hot_pixels_lin;
            end

            filename = char(filename);
            im_size = obj.im_size;

            nPix = prod(im_size);
            fid = fopen(filename, 'rb', 'ieee-le');
            if fid < 0
                error('Could not open file: %s', filename);
            end

            cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>

            vals = fread(fid, Inf, '*uint32');

            if isempty(vals)
                nFrames = 0;
                frames = false(im_size(1), im_size(2), 0);
                obj.latest_intensity = zeros(im_size);
                return;
            end

            isMarker = vals == uint32(nPix);

            % Skip the count word preceding the pixels of each sensor half.
            firstHeader = [1; find(isMarker(1:end-1)) + 1];
            secondHeader = firstHeader + double(vals(firstHeader)) + 1;
            isHit = ~isMarker;
            isHit([firstHeader; secondHeader]) = false;

            frameNumsAll = cumsum(double(isMarker)) + 1;
            frameNums = frameNumsAll(isHit);
            nFrames = nnz(isMarker) + double(~isMarker(end));

            idx = double(vals(isHit)) + 1;
            bad = idx < 1 | idx > nPix;

            if any(bad)
                error(['Sparse file contains pixel IDs outside the valid image range.\n' ...
                    'File: %s'], filename);
            end

            if ~all(keepVec)
                keep = keepVec(idx);
                idx = idx(keep);
                frameNums = frameNums(keep);
            end

            linearIdx = idx + (frameNums - 1) * nPix;
            framesStream = false(nPix, nFrames);
            framesStream(linearIdx) = true;
            frames = permute( ...
                reshape(framesStream, im_size(2), im_size(1), nFrames), ...
                [2 1 3]);

            obj.latest_intensity = sum(frames,3);
        end

        function [pixelIdx, mask] = make_image_mask(obj,I)
            %MAKE_IMAGE_MASK Select image pixels by adding and subtracting regions.
            %   pixelIdx = obj.make_image_mask(I) opens an interactive mask editor for the
            %   finite, real 2-D array I. Click Done to return the selected pixels as a
            %   column vector of MATLAB linear indices: pixelIdx = find(mask).
            %
            %   Omit I to use obj.latest_intensity. The image must match obj.im_size.
            %   The drawn selection is stored in obj.im_mask in full sensor
            %   coordinates, with pixels outside the current image unselected.
            %   Changing image_width crops this stored selection without losing it.
            %   Outputs match the current image size and exclude hot pixels:
            %   mask = obj.keep_mask and pixelIdx = find(mask).
            %
            %   Controls:
            %     Mode          Toggle between adding and subtracting regions.
            %     Selection     Rectangle, circle, or polygon.
            %     Draw region   Draw a rectangle/circle, then move or resize it and
            %                   double-click the shape to apply it. For polygons, click
            %                   vertices and double-click to finish and apply the shape.
            %                   Press Esc to cancel while drawing. While positioning a
            %                   rectangle/circle, right-click and delete it to cancel.
            %     Maximum       Adjust the intensity mapped to the hottest colour.
            %     Reset mask    Clear the selection.
            %     Done          Close the editor and return the current selection.
            %
            %   Closing the window also returns the current selection; an unfinished
            %   drawing is discarded. The intensity slider changes only the display.
            %   Requires Image Processing Toolbox.
            %
            %   Example:
            %       [idx, mask] = obj.make_image_mask(intensityImage);
            %       selectedValues = intensityImage(idx);
            %       maskedImage = intensityImage;
            %       maskedImage(~mask) = 0;

            if nargin < 2 || isempty(I)
                I = obj.latest_intensity;
            end

            validateattributes(I, {'numeric', 'logical'}, ...
                {'2d', 'real', 'finite', 'nonempty', 'nonsparse'}, mfilename, 'I', 1);
            if ~isequal(size(I), obj.im_size)
                error('The intensity image must have size obj.im_size.');
            end
            
            [nRows, nCols] = size(I);
            sensorKeep = reshape(obj.hot_pixels_lin, nCols, nRows).';
            I(~sensorKeep) = 0;
            mask = false(nRows, nCols);
            overlayAlpha = 0.35;
            overlayColour = [0, 0.35, 1];

            % Start at zero for nonnegative images. Also allow negative-valued data.
            cMin = min(0, double(min(I(:))));
            cMax = double(max(I(:)));
            if cMax <= cMin
                cMax = cMin + max(1, 0.01 * abs(cMin));
            end
            minimumMaximum = cMin + 0.001 * (cMax - cMin);

            fig = uifigure('Name', 'Image mask', 'WindowStyle', 'normal', ...
                'Position', [100, 100, 1000, 700], 'Visible', 'off', ...
                'CloseRequestFcn', @finish);
            windowCleanup = onCleanup(@() obj.deleteIfValid(fig)); %#ok<NASGU>

            layout = uigridlayout(fig, [1, 2]);
            layout.ColumnWidth = {'1x', 230};
            layout.Padding = [12, 12, 12, 12];

            ax = uiaxes(layout);
            ax.Layout.Column = 1;
            hImage = imagesc(ax, I, [cMin, cMax]);
            axis(ax, 'image');
            ax.XLim = [0.5, nCols + 0.5];
            ax.YLim = [0.5, nRows + 0.5];
            colormap(ax, hot(256));
            colorbar(ax);
            title(ax, 'Blue pixels are selected');
            xlabel(ax, 'Column');
            ylabel(ax, 'Row');
            disableDefaultInteractivity(ax);
            ax.Toolbar.Visible = 'off';

            % A truecolour image keeps the overlay blue when the colour limits change.
            hold(ax, 'on');
            blueImage = repmat(reshape(single(overlayColour), 1, 1, 3), nRows, nCols);
            overlay = image(ax, 'CData', blueImage, ...
                'AlphaData', zeros(nRows, nCols), 'AlphaDataMapping', 'none', ...
                'HitTest', 'off', 'PickableParts', 'none');
            hold(ax, 'off');

            panel = uigridlayout(layout, [11, 1]);
            panel.Layout.Column = 2;
            panel.Padding = [4, 4, 4, 4];
            panel.RowHeight = {34, 22, 32, 36, 160, 40, 54, 24, '1x', 36, 36};

            modeButton = uibutton(panel, 'state', 'Text', 'Mode: ADD', ...
                'FontWeight', 'bold', 'ValueChangedFcn', @toggleMode);
            uilabel(panel, 'Text', 'Selection shape');
            shapeMenu = uidropdown(panel, ...
                'Items', {'Rectangle', 'Circle', 'Polygon'}, 'Value', 'Rectangle');
            drawButton = uibutton(panel, 'Text', 'Draw region', ...
                'ButtonPushedFcn', @drawRegion);
            uilabel(panel, 'WordWrap', 'on', 'VerticalAlignment', 'top', ...
                'Text', sprintf(['Click Draw region, then draw a shape.\n\n' ...
                'Rectangles/circles: move or resize, then double-click to apply.\n\n' ...
                'Polygons: double-click to finish. Esc cancels drawing.']));
            maximumLabel = uilabel(panel, 'WordWrap', 'on', ...
                'Text', sprintf('Maximum intensity: %.5g', cMax));
            uislider(panel, 'Limits', [minimumMaximum, cMax], 'Value', cMax, ...
                'MajorTicks', [], 'MinorTicks', [], ...
                'ValueChangingFcn', @changeMaximum, ...
                'ValueChangedFcn', @changeMaximum);
            countLabel = uilabel(panel, 'Text', 'Selected pixels: 0');
            resetButton = uibutton(panel, 'Text', 'Reset mask', ...
                'ButtonPushedFcn', @resetMask);
            resetButton.Layout.Row = 10;
            doneButton = uibutton(panel, 'Text', 'Done', ...
                'FontWeight', 'bold', 'ButtonPushedFcn', @finish);
            doneButton.Layout.Row = 11;

            fig.Visible = 'on';
            % ROI confirmation can resume uiwait; only closing the editor ends editing.
            waitfor(fig);
            sensorMask = false(512, 512);
            firstRow = floor((512 - nRows) / 2) + 1;
            sensorMask(firstRow:firstRow + nRows - 1, :) = mask;
            obj.im_mask = sensorMask;
            mask = obj.keep_mask;
            pixelIdx = find(mask);

            function toggleMode(src, ~)
                if src.Value
                    src.Text = 'Mode: SUBTRACT';
                else
                    src.Text = 'Mode: ADD';
                end
            end

            function drawRegion(~, ~)
                % Prevent other mask edits while an ROI is drawn or positioned.
                setMaskControls('off');
                controlCleanup = onCleanup(@() setMaskControls('on')); %#ok<NASGU>
                subtractRegion = modeButton.Value;
                roi = [];

                try
                    switch shapeMenu.Value
                        case 'Rectangle'
                            roi = drawrectangle(ax, 'Color', overlayColour, ...
                                'FaceAlpha', 0.15);
                        case 'Circle'
                            roi = drawcircle(ax, 'Color', overlayColour, ...
                                'FaceAlpha', 0.15);
                        case 'Polygon'
                            roi = drawpolygon(ax, 'Color', overlayColour, ...
                                'FaceAlpha', 0.15);
                    end

                    if ~isgraphics(fig) || isempty(roi) || ~isvalid(roi)
                        return
                    end
                    roiCleanup = onCleanup(@() obj.deleteIfValid(roi)); %#ok<NASGU>

                    % Esc cancels drawing. Circles use Center/Radius, not Position.
                    if isa(roi, 'images.roi.Circle')
                        if isempty(roi.Center) || isempty(roi.Radius) || roi.Radius == 0
                            return
                        end
                    elseif isempty(roi.Position)
                        return
                    end

                    % Allow adjustment before committing rectangles and circles.
                    if isa(roi, 'images.roi.Rectangle') || isa(roi, 'images.roi.Circle')
                        roi.InteractionsAllowed = 'all';
                        wait(roi);  % Double-click the shape to apply it.
                        if ~isgraphics(fig) || ~isvalid(roi)
                            return
                        end
                    end

                    % Specify the source image explicitly: the axes also has an overlay.
                    regionMask = createMask(roi, hImage);
                    if subtractRegion
                        mask = mask & ~regionMask;
                    else
                        mask = mask | regionMask;
                    end
                    refreshMask();
                catch err
                    % Closing the window or deleting the shape cancels the selection.
                    if isgraphics(fig) && (isempty(roi) || isvalid(roi))
                        uialert(fig, err.message, 'Could not draw region');
                    end
                end
            end

            function setMaskControls(state)
                if ~isgraphics(fig)
                    return
                end
                controls = {modeButton, shapeMenu, drawButton, resetButton, doneButton};
                for k = 1:numel(controls)
                    controls{k}.Enable = state;
                end
            end

            function refreshMask()
                selected = mask & sensorKeep;
                overlay.AlphaData = overlayAlpha .* selected;
                countLabel.Text = sprintf('Selected pixels: %d', nnz(selected));
            end

            function resetMask(~, ~)
                mask(:) = false;
                refreshMask();
            end

            function changeMaximum(~, event)
                if ~isgraphics(fig)
                    return
                end
                ax.CLim = [cMin, event.Value];
                maximumLabel.Text = sprintf('Maximum intensity: %.5g', event.Value);
            end

            function finish(~, ~)
                obj.deleteIfValid(fig);
            end
        end

        function deleteIfValid(~, h)
            % Clean up figures and ROIs, including after a cancelled drawing or an error.
            if ~isempty(h) && isvalid(h)
                delete(h);
            end
        end

        %% Correlation measurements

        %%

        %% Auto-updating of useful internal parameters
        function value = get.im_size(obj)
            width = obj.image_width;
            if isempty(width)
                width = 512;
            end
            value = [width 512];
        end

        function value = get.im_size_prev(obj)
            width = obj.image_width_prev;
            if isempty(width)
                width = 512;
            end
            value = [width 512];
        end

        function value = get.frame_separator(obj)
            value = prod(obj.im_size);
        end

        function value = get.hot_pixels_lin(obj)
            % Keep the stored calibration intact; crop only this computed view.
            im_size = obj.im_size;
            if isempty(obj.hot_pixels)
                value = true(prod(im_size), 1);
                return
            end

            sensorKeep = logical(obj.hot_pixels);
            if isequal(size(sensorKeep), [512 512])
                firstRow = floor((512 - im_size(1)) / 2) + 1;
                sensorKeep = sensorKeep(firstRow:firstRow + im_size(1) - 1, :);
            elseif ~isequal(size(sensorKeep), im_size)
                error('hot_pixels must be 512-by-512 or have size obj.im_size.');
            end
            value = reshape(sensorKeep.', [], 1);
        end

        function value = get.keep_mask(obj)
            im_size = obj.im_size;
            value = reshape(obj.hot_pixels_lin, im_size(2), im_size(1)).';
            if ~isempty(obj.im_mask)
                selection = logical(obj.im_mask);
                if ~ismatrix(selection) || size(selection, 2) ~= 512 || size(selection, 1) > 512
                    error('im_mask must have 512 columns and at most 512 rows.');
                end

                % Also accept masks drawn with the previous class version:
                % place a smaller mask at the sensor centre, leaving new pixels false.
                if size(selection, 1) < 512
                    sensorMask = false(512, 512);
                    firstRow = floor((512 - size(selection, 1)) / 2) + 1;
                    sensorMask(firstRow:firstRow + size(selection, 1) - 1, :) = selection;
                    selection = sensorMask;
                end

                % Use the same centred crop as the hot-pixel calibration.
                firstRow = floor((512 - im_size(1)) / 2) + 1;
                value = value & selection(firstRow:firstRow + im_size(1) - 1, :);
            end
        end

        function value = get.keep_vec(obj)
            % Sparse pixel IDs index this row-major vector, not keep_mask(:).
            value = reshape(obj.keep_mask.', [], 1);
        end

    end
end

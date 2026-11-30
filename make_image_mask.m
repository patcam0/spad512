function [pixelIdx, mask] = make_image_mask(I)
%MAKE_IMAGE_MASK Select image pixels by adding and subtracting regions.
%   pixelIdx = make_image_mask(I) opens an interactive mask editor for the
%   finite, real 2-D array I. Click Done to return the selected pixels as a
%   column vector of MATLAB linear indices: pixelIdx = find(mask).
%
%   [pixelIdx, mask] = make_image_mask(I) also returns the logical mask,
%   with the same size and orientation as I. Selected pixels are true.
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
%       [idx, mask] = make_image_mask(intensityImage);
%       selectedValues = intensityImage(idx);
%       maskedImage = intensityImage;
%       maskedImage(~mask) = 0;

    validateattributes(I, {'numeric', 'logical'}, ...
        {'2d', 'real', 'finite', 'nonempty', 'nonsparse'}, mfilename, 'I', 1);

    [nRows, nCols] = size(I);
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
    windowCleanup = onCleanup(@() deleteIfValid(fig)); %#ok<NASGU>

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
            roiCleanup = onCleanup(@() deleteIfValid(roi)); %#ok<NASGU>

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
        overlay.AlphaData = overlayAlpha .* mask;
        countLabel.Text = sprintf('Selected pixels: %d', nnz(mask));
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
        deleteIfValid(fig);
    end
end

function deleteIfValid(obj)
% Clean up figures and ROIs, including after a cancelled drawing or an error.
    if ~isempty(obj) && isvalid(obj)
        delete(obj);
    end
end

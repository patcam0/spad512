%%
clear all
addpath(genpath('C:\Users\Lab\Dropbox\Patrick PhD\Code\MATLAB\Functions'))
addpath(genpath('D:\Patrick\Code\Matlab\equipment'))
addpath(genpath('C:\Users\Lab\Dropbox\Postdoc Naples\Code\Matlab\Superkick\superkick functions'))
hot_pixels = readmatrix('\\NAS-Cardano-NEW\Instruments Control\SPAD512\spad_hot_pixels_512.txt');

%%
host = '127.0.0.1';  % More reliable than 'localhost' if the server uses IPv4
port = 9999;
cam = spad_cam(host,port);
%% Set up basic acquisition:
cam.verbose = true;
% Define acquisition parameters
cam.bits = 1;
cam.measurement_time = 20;
cam.frames = 10000;
cam.frame_trigger = 0;
cam.overlap = 1;
cam.sparse = 1;
cam.stream = 0;


ram_disk_path = ['F:\'];
cam.setSaveFolder(ram_disk_path);
try
cam.clearDirectory;
end
%% 1. Take a set of images 

cam.image_width = 256; 
cam.imageAcquisition; 


%% 2. Reading images.
%% 
%% 2.1 Update hot pixels array:
cam.hot_pixels = hot_pixels; 
cam.prepHotpixels(cam.hot_pixels);

%% 2.2 Read single file:

filename = "F:\data\intensity_images\acq00000\RAW00000.bin";
[frames, nFrames] = cam.read_sparse_frames_fast(filename);
frames_sum = squeeze(sum(frames,3));
figure
imagesc(frames_sum)
axis image 
colormap hot
clim([0 0.1*max(frames_sum,[],'all')])

%% 2.3 Choose regions to ignore:


[pixelIdx, mask] = cam.make_image_mask;

figure
imagesc((mask).*cam.latest_intensity) 
axis image
colormap hot
% clim([0 0.05*max(cam.latest_intensity(:))])

%% 3. Correlation measurement
%%
%% 3.1 Take long acquisition (10s)
cam.clearDirectory;

cam.measurement_time = 0.02;
cam.frames = 100*100000;
cam.image_width = 256; 
cam.imageAcquisition; 

%% 3.2 Set folders to loop over

folder_names = dir('F:\data\intensity_images'); 
folder_names = {folder_names.name};
folder_names = folder_names(4:end)
%% 3.3 Loop over folders

cam.correlation_settings = {
    'BinSize',             [2 2];
    'BinMode',             'binary';  % Or 'sum'
    'FramesPerBlock',      100000;
    'ComputeCorrelation',  true;
    'SparseCorrelation',   true
    };

folder_count = 0; 
for folder = folder_names
    folder_count = folder_count + 1

    files = dir([cam.save_path '\data\intensity_images\' char(folder)]);
    files = {files.name};
    files = files(3:end);


    file_count = 0;
    for file = files
        file_count = file_count + 1;

        
        [I, R, nFrames, ~] = ...
            cam.read_sparse_intensity_correlation([cam.save_path '\data\intensity_images\' char(folder) '\' char(file)]);

        if folder_count==1 && file_count==1
            I_tot = zeros(size(I));
            R_tot = zeros(size(R), 'like', R);
            nFrames_tot = 0;
        end

        I_tot = I_tot + I; 
        R_tot = R_tot + R; 
        nFrames_tot= nFrames_tot+ nFrames;

        

    end

end


%% Check correlations
I_lin = reshape(I_tot,prod(size(I_tot)),1);
figure
imagesc(I_tot)
axis image
colormap hot

R_corr = full(R_tot);
% R_corr = R_corr - mean(R_corr,'all');
R_corr = R_corr - I_lin*I_lin.'/nFrames_tot;
R_corr(eye(size(R_corr))==1) = 0;

% D = Correlation_reader2(R_corr,I_tot);
D = Convolution_reader(R_corr,I_tot);
figure
imagesc(D)
axis image
colormap hot
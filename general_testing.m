%%
% clear all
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
cam.clearDirectory;
%% 1. Take a set of images 

cam.image_width = 512; 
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
imagesc(flipud(mask).*cam.latest_intensity) 
axis image
colormap hot
% clim([0 0.05*max(cam.latest_intensity(:))])
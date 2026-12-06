%% Patient 1
close all
clear
clc
% Data Sampling Rate: 256 Hz
% *************************
% Channels in EDF Files (Columns):
% **********************
% Channel 1: FP1-F7            ||
% Channel 2: F7-T7               ||    Channel 3: T7-P7          ||    Channel 4: P7-O1
% Channel 5: -                       ||    Channel 6: FP1-F3        ||    Channel 7: F3-C3
% Channel 8: C3-P3              ||    Channel 9: P3-O1          ||    Channel 10: -
% Channel 11: FZ-CZ            ||    Channel 12: CZ-PZ        ||    Channel 13: -
% Channel 14: FP2-F4          ||    Channel 15: F4-C4         ||    Channel 16: C4-P4
% Channel 17: P4-O2           ||    Channel 18: -                  ||    Channel 19: FP2-F8
% Channel 20: F8-T8            ||    Channel 21: T8-P8         ||     Channel 22: P8-O2
% Channel 23: -                    ||    Channel 24: P7-T7          ||    Channel 25: T7-FT9
% Channel 26: FT9-FT10     ||     Channel 27: FT10-T8     ||     Channel 28: T8-P8
%% Reading Files
% File Start Time: 18:07:19        -- >    File End Time: 19:07:43
% Reading file chb12_29_data
importfile('chb12_29_data')
chb12_29 = data;
clear data
Seconds_29 = 3624;
size_file_29 = size(chb12_29);

step_29  = Seconds_29 / size_file_29(1);    %Precession per row

Fs = 1/step_29;                          %Number of rows in one second
% Reading file chb12_32_data
importfile('chb12_32_data')
chb12_32 = data;
clear data

Seconds_32 = 3600;
size_file_32 = size(chb12_32);

%% Data preprocessing
% converting nulls to zeros
chb12_29(isnan(chb12_29)) = 0;
chb12_32(isnan(chb12_32))=0;
% Filteration Step : Removing 60 Hz
Hd = Hz_60_Filter();
% fvtool(Hd)
% figure;
% subplot(2,1,1)
% plot_fft(mean(chb12_29(:,:),2),256)
% title("Frequency spectrum of the mean of 29 channels before filtration")
chb12_29 = filter(Hd, chb12_29);
% subplot(2,1,2)
% plot_fft(mean(chb12_29(:,:),2),256)
% title("Frequency spectrum of the mean of 29 channels after filtration")
chb12_32 =filter(Hd,chb12_32);
% Seperating free and seizure parts of each channel
% Seizure 1 Start Time: 107 seconds          -->    Seizure 1 End Time:  146 seconds
% Seizure 2 Start Time: 554 seconds          -->    Seizure 2 End Time:  592 seconds
% Seizure 3 Start Time: 1163 seconds        -->    Seizure 3 End Time:  1199 seconds
% Seizure 4 Start Time: 1401 seconds        -->   Seizure 4 End Time:  1447 seconds
% Seizure 5 Start Time:  1884 seconds       -->   Seizure 5 End Time: 1921 seconds
% Seizure 6 Start Time: 3557 seconds        -->   Seizure 6 End Time: 3584 seconds
Free1= get_part(1,106,Fs,size_file_29(2),chb12_29);
S1 = get_part(107,146,Fs,size_file_29(2),chb12_29);
Free2= get_part(147,553,Fs,size_file_29(2),chb12_29);
S2 = get_part(554,592,Fs,size_file_29(2),chb12_29);
Free3= get_part(593,1162,Fs,size_file_29(2),chb12_29);
S3 = get_part(1163,1199,Fs,size_file_29(2),chb12_29);
Free4= get_part(1200,1400,Fs,size_file_29(2),chb12_29);
S4 = get_part(1401,1447,Fs,size_file_29(2),chb12_29);
Free5= get_part(1448,1883,Fs,size_file_29(2),chb12_29);
S5 = get_part(1884,1921,Fs,size_file_29(2),chb12_29);
Free6= get_part(1922,3556,Fs,size_file_29(2),chb12_29);
S6 = get_part(3557,3584,Fs,size_file_29(2),chb12_29);
Free7= get_part(3585,Seconds_29,Fs,size_file_29(2),chb12_29);
%% Seizures and free concatenation into 2 arrays
% Concatenate Seizures only
Slength = length(S1) + length(S2) + length(S3) + length(S4) + length(S5) + length(S6);
L1 = length(S1);
L2 = L1+length(S2);
L3 = L2+length(S3);
L4 = L3+length(S4);
L5 = L4+length(S5);
L6 = L5+length(S6);
Seizures = zeros(Slength,size_file_29(2));
Seizures(1:L1,:) = S1;    %107:146
Seizures(L1+1:L2,:) = S2;     %554:592
Seizures(L2+1:L3,:) = S3;    %1163:1199
Seizures(L3+1:L4,:) = S4;    %1401:1447
Seizures(L4+1:L5,:) = S5;    %1884:1921
Seizures(L5+1:L6,:) = S6;   %3557:3584
%---------------------------------------------------------------
% Concatenate Free only
Flength = length(Free1) + length(Free2) + length(Free3) + length(Free4) + length(Free5) + length(Free6) + length(Free7);
L1 = length(Free1);
L2 = L1+length(Free2);
L3 = L2+length(Free3);
L4 = L3+length(Free4);
L5 = L4+length(Free5);
L6 = L5+length(Free6);
Free = zeros(Flength,size_file_29(2));
Free(1:L1,:) = Free1;     %1:106
Free(L1+1:L2,:) = Free2;  %147:553
Free(L2+1:L3,:) = Free3;  %593:1162
Free(L3 +1:L4,:) = Free4;     %1200:1400
Free(L4+1:L5,:) = Free5;  %1448:1883
Free(L5 +1:L6,:) = Free6;     %1922:3556
Free(L6 +1:length(Free),:) = Free7;  %3585:3624
%% Comparing mean of 29 channel in time and frequency
% Taking a subset of the "FREE" array of length equal to that of the
% "Seizure" Array.
% 1)Plotting this subset beside the seizure array in time in 1 plot
% 2)Plotting Frequency content of Seizure-only signal
% 3)Plotting Frequency content of Seizure-FREE signal

t_29Free = linspace(1,length(Seizures)/Fs,length(Seizures));
t_29Seizures = linspace((length(Seizures)+1)/Fs,2*length(Seizures)/Fs,length(Seizures));
t_32 = linspace(1,length(chb12_32)/Fs,length(chb12_32));

% total = [Seizures;Free];
% time = linspace(1,length(chb12_29)/Fs,length(chb12_29));

%% Select Channels & averaging

i = 10;
ch1 = false; ch2 = false; ch3 = false;
ch4 = false; ch5 = false; ch6 = false;
ch7 = false; ch8 = false; ch9 = false;
ch10= false; ch11= false; ch12= false;
ch13= false; ch14= false; ch15= false;
ch16= false; ch17= false; ch18= false;
ch19= false; ch20= false; ch21= false;
ch22= false; ch23= false; ch24= false;
ch25= false; ch26= false; ch27= true;
ch28= true; ch29= true;

selected_channels = [ch1 ch2 ch3 ch4 ch5 ch6 ch7 ch8 ch9 ch10 ch11 ch12 ch13 ch14 ch15 ch16 ch17 ch18 ch19 ch20 ch21 ch22 ch23 ch24 ch25 ch26 ch27 ch28 ch29];

averageS = zeros(length(Seizures),1);
averageF = zeros(length(Free),1);

for n = 1:size_file_29(2)
    if(selected_channels(n) == 1)
        averageS = averageS + Seizures(:,n);
        averageF = averageF + Free(:,n);

    end
end
averageS = averageS / sum(selected_channels);
averageF = averageF / sum(selected_channels);


% Defining Different windows
w_rect256 = get_window(256,'Rectangular');
w_rect512 = get_window(512,'Rectangular');

w_tri256 = get_window(256,'triangular');
w_tri512 = get_window(512,'triangular');

w_hamm256 = get_window(256,'hamming');
w_hamm512 = get_window(512,'hamming');

w_black256 = get_window(256,'blackman');
w_black512 = get_window(512,'blackman');
%% Rect
% Window length = 256
%%%%%%%%%% FFT size=256 %%%%%%%%%%%%%%%%%%%%%%

% No overlap
figure('Name','Rect window, length 256 - No overlap-fft size = 256');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'rectL256Nofft256Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_rect256,'OverlapLength',0,'FFTLength',256,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 


title('Free')
subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'rectL256Nofft256Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_rect256,'OverlapLength',0,'FFTLength',256,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')


% overlap with 128
figure('Name','Rect window, length 256 - Overlap ratio=1/2 - fft size = 256');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'rectL256Overfft256Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_rect256,'OverlapLength',128,'FFTLength',256,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'rectL256Overfft256Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_rect256,'OverlapLength',128,'FFTLength',256,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')


%%%%%%%%%% FFT size=512 %%%%%%%%%%%%%%%%%%%%%%

% No overlap with different FFT size = 512
figure('Name','Rect window, length 256 - No overlap-fft size = 512');
subplot(2,1,1)


ImageFolder = fullfile('dataSet', 'rectL256Nofft512Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_rect256,'OverlapLength',0,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'rectL256Nofft512Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_rect256,'OverlapLength',0,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')

% overlap with 128
figure('Name','Rect window, length 256 - Overlap ratio=1/2 - fft size = 512');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'rectL256Overfft512Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_rect256,'OverlapLength',128,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'rectL256Overfft512Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_rect256,'OverlapLength',128,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')
%% Window length = 512
%%%%%%%%%% FFT size=512 %%%%%%%%%%%%%%%%%%%%%%

% No overlap with different FFT size = 512
figure('Name','Rect window, length 512 - No overlap-fft size = 512');
subplot(2,1,1)


ImageFolder = fullfile('dataSet', 'rectL512nofft512Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_rect512,'OverlapLength',0,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 


title('Free')

subplot(2,1,2)


ImageFolder = fullfile('dataSet', 'rectL512nofft512Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_rect512,'OverlapLength',0,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 



title('Seizures')

% overlap with 256
figure('Name','Rect window, length 512 - Overlap ratio=1/2 - fft size = 512');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'rectL512Overfft512Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_rect512,'OverlapLength',256,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'rectL512Overfft512Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_rect512,'OverlapLength',256,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 
title('Seizures')


%%%%%%%%%% FFT size=1024 %%%%%%%%%%%%%%%%%%%%%%
% No overlap
figure('Name','Rect window, length 512 - No overlap-fft size = 1024');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'rectL512Nofft1024Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_rect512,'OverlapLength',0,'FFTLength',1024,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'rectL512Nofft1024Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_rect512,'OverlapLength',0,'FFTLength',1024,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 


title('Seizures')



% overlap with 256
figure('Name','Rect window, length 512 - Overlap ratio=1/2 - fft size = 1024');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'rectL512Overfft1024Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_rect512,'OverlapLength',256,'FFTLength',1024,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 


title('Free')

subplot(2,1,2)


ImageFolder = fullfile('dataSet', 'rectL512Overfft1024Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_rect512,'OverlapLength',256,'FFTLength',1024,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')
%---------------------------------------------------------------
%% Tri
% Window length = 256
%%%%%%%%%% FFT size=256 %%%%%%%%%%%%%%%%%%%%%%

% No overlap
figure('Name','Rect window, length 256 - No overlap-fft size = 256');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'TriL256Nofft256Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_tri256,'OverlapLength',0,'FFTLength',256,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 


title('Free')
subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'TriL256Nofft256Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_tri256,'OverlapLength',0,'FFTLength',256,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')


% overlap with 128
figure('Name','Rect window, length 256 - Overlap ratio=1/2 - fft size = 256');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'TriL256Overfft256Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_tri256,'OverlapLength',128,'FFTLength',256,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'TriL256Overfft256Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_tri256,'OverlapLength',128,'FFTLength',256,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')


%%%%%%%%%% FFT size=512 %%%%%%%%%%%%%%%%%%%%%%

% No overlap with different FFT size = 512
figure('Name','Rect window, length 256 - No overlap-fft size = 512');
subplot(2,1,1)


ImageFolder = fullfile('dataSet', 'TriL256Nofft512Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_tri256,'OverlapLength',0,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'TriL256Nofft512Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_tri256,'OverlapLength',0,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')

% overlap with 128
figure('Name','Rect window, length 256 - Overlap ratio=1/2 - fft size = 512');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'TriL256Overfft512Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_tri256,'OverlapLength',128,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'TriL256Overfft512Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_tri256,'OverlapLength',128,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')
%% Window length = 512
%%%%%%%%%% FFT size=512 %%%%%%%%%%%%%%%%%%%%%%

% No overlap with different FFT size = 512
figure('Name','Rect window, length 512 - No overlap-fft size = 512');
subplot(2,1,1)


ImageFolder = fullfile('dataSet', 'TriL512Nofft512Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_tri512,'OverlapLength',0,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 


title('Free')

subplot(2,1,2)


ImageFolder = fullfile('dataSet', 'TriL512Nofft512Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_tri512,'OverlapLength',0,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 



title('Seizures')

% overlap with 256
figure('Name','Rect window, length 512 - Overlap ratio=1/2 - fft size = 512');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'TriL512Overfft512Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_tri512,'OverlapLength',256,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'TriL512Overfft512Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_tri512,'OverlapLength',256,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 
title('Seizures')


%%%%%%%%%% FFT size=1024 %%%%%%%%%%%%%%%%%%%%%%
% No overlap
figure('Name','Rect window, length 512 - No overlap-fft size = 1024');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'TriL512Nofft1024Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_tri512,'OverlapLength',0,'FFTLength',1024,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'TriL512Nofft1024Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_tri512,'OverlapLength',0,'FFTLength',1024,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 


title('Seizures')



% overlap with 256
figure('Name','Rect window, length 512 - Overlap ratio=1/2 - fft size = 1024');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'TriL512Overfft1024Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_tri512,'OverlapLength',256,'FFTLength',1024,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 


title('Free')

subplot(2,1,2)


ImageFolder = fullfile('dataSet', 'TriL512Overfft1024Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_tri512,'OverlapLength',256,'FFTLength',1024,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')
%---------------------------------------------------------------


%% Ham
%%%%%%%%%% FFT size=256 %%%%%%%%%%%%%%%%%%%%%%

% No overlap
figure('Name','Rect window, length 256 - No overlap-fft size = 256');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'HamL256Nofft256Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_hamm256,'OverlapLength',0,'FFTLength',256,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 


title('Free')
subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'HamL256Nofft256Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_hamm256,'OverlapLength',0,'FFTLength',256,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')


% overlap with 128
figure('Name','Rect window, length 256 - Overlap ratio=1/2 - fft size = 256');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'HamL256Overfft256Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_hamm256,'OverlapLength',128,'FFTLength',256,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'HamL256Overfft256Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_hamm256,'OverlapLength',128,'FFTLength',256,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')


%%%%%%%%%% FFT size=512 %%%%%%%%%%%%%%%%%%%%%%

% No overlap with different FFT size = 512
figure('Name','Rect window, length 256 - No overlap-fft size = 512');
subplot(2,1,1)


ImageFolder = fullfile('dataSet', 'HamL256Nofft512Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_hamm256,'OverlapLength',0,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'HamL256Nofft512Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_hamm256,'OverlapLength',0,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')

% overlap with 128
figure('Name','Rect window, length 256 - Overlap ratio=1/2 - fft size = 512');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'HamL256Overfft512Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_hamm256,'OverlapLength',128,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'HamL256Overfft512Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_hamm256,'OverlapLength',128,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')
%% Window length = 512
%%%%%%%%%% FFT size=512 %%%%%%%%%%%%%%%%%%%%%%

% No overlap with different FFT size = 512
figure('Name','Rect window, length 512 - No overlap-fft size = 512');
subplot(2,1,1)


ImageFolder = fullfile('dataSet', 'HamL512nofft512Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_hamm512,'OverlapLength',0,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 


title('Free')

subplot(2,1,2)


ImageFolder = fullfile('dataSet', 'HamL512nofft512Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_hamm512,'OverlapLength',0,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 



title('Seizures')

% overlap with 256
figure('Name','Rect window, length 512 - Overlap ratio=1/2 - fft size = 512');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'HamL512Overfft512Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_hamm512,'OverlapLength',256,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'HamL512Overfft512Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_hamm512,'OverlapLength',256,'FFTLength',512,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 
title('Seizures')


%%%%%%%%%% FFT size=1024 %%%%%%%%%%%%%%%%%%%%%%
% No overlap
figure('Name','Rect window, length 512 - No overlap-fft size = 1024');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'HamL512Nofft1024Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_hamm512,'OverlapLength',0,'FFTLength',1024,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Free')

subplot(2,1,2)

ImageFolder = fullfile('dataSet', 'HamL512Nofft1024Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_hamm512,'OverlapLength',0,'FFTLength',1024,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 


title('Seizures')



% overlap with 256
figure('Name','Rect window, length 512 - Overlap ratio=1/2 - fft size = 1024');
subplot(2,1,1)

ImageFolder = fullfile('dataSet', 'HamL512Overfft1024Free'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageF(1:length(Seizures)),Fs,'Window',w_hamm512,'OverlapLength',256,'FFTLength',1024,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 


title('Free')

subplot(2,1,2)


ImageFolder = fullfile('dataSet', 'HamL512Overfft1024Seziure'); if ~exist(ImageFolder, 'dir'), mkdir(ImageFolder); end
s = stft(averageS,Fs,'Window',w_hamm512,'OverlapLength',256,'FFTLength',1024,'FrequencyRange','onesided');
smag = abs(s);      % get magnitude of stft
smag=rescale(smag);  % rescale it between 0 to 1
mIm = im2uint8(smag);% to convert it to uint8
mImRGB=ind2rgb(mIm,jet(128)); % to convert it to colorheat which similar to spectrum displayed by matlab(not exactly)
file_name = sprintf('Image%d.png', i)% name Image with a sequence of number, ex Image1.png , Image2.png....
fullFileName = fullfile(ImageFolder, file_name);
imgName = fullfile(ImageFolder, ['Image_', num2str(i), '.png']);
imwrite(mImRGB,imgName) ; 

title('Seizures')
%---------------------------------------------------------------

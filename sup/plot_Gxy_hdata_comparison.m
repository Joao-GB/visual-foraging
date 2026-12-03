function plot_Gxy_hdata_comparison
    % Sanity check: subplots won't match in scale, only in general shape,
    % since only gx/gy are calibrated in screen pixels.
    % Assumes, based on https://psychtoolbox.org/docs/Eyelink-NewestFloatSampleRaw,
    % that when running the task with lines
    %  Eyelink('Command', 'file_sample_data = LEFT,RIGHT,GAZE,HREF,RAW,AREA,GAZERES,BUTTON,STATUS,INPUT,HMARKER');
    %  Eyelink('Command', 'inputword_is_window = ON');
    % the edf file saves relevant raw info at FSAMPLE.hdata 
    % (here for left eye, row 1 of gx/gy):
    % - rows 1, 2: x, y sensor position of the pupil
    % - rows 3, 4: x, y sensor position of the corneal reflection

    %% don't forget to replace properly the path to files
    dataRange = 1:1000;

    % HR = with headrest
    hredf = edfmex('/home/kaneda/Documents/GitHub/visual-foraging/out/e00_09_100trl_headrest.edf');
    figure; subplot(2,1,1);
    plot(hredf.FSAMPLE.gx(1,dataRange)'); hold on; plot(hredf.FSAMPLE.gy(1,dataRange)'); title('HR: Eye trace w/ gx and gy')
    subplot(2,1,2); 
    plot(double(hredf.FSAMPLE.hdata(1,dataRange)')-double(hredf.FSAMPLE.hdata(3,dataRange)')); hold on; plot(double(hredf.FSAMPLE.hdata(2,dataRange)')-double(hredf.FSAMPLE.hdata(4,dataRange)')); title('HR: Eye trace w/ hdata(1:4,)')
    
    % HF = head-free
    hfedf = edfmex('/home/kaneda/Documents/GitHub/visual-foraging/out/e00_09_100trl_headfree.edf'); 
    figure; subplot(2,1,1);
    plot(hfedf.FSAMPLE.gx(1,dataRange)'); hold on; plot(hfedf.FSAMPLE.gy(1,dataRange)'); title('HF: Eye trace w/ gx and gy')
    subplot(2,1,2); 
    plot(double(hfedf.FSAMPLE.hdata(1,dataRange)')-double(hfedf.FSAMPLE.hdata(3,dataRange)')); hold on; plot(double(hfedf.FSAMPLE.hdata(2,dataRange)')-double(hfedf.FSAMPLE.hdata(4,dataRange)')); title('HF: Eye trace w/ hdata(1:4,)')
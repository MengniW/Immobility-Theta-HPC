function convert_mpg_range_to_mp4(inFile, ranges, outFile, contrast)
%CONVERT_MPG_RANGE_TO_MP4  Export selected frame ranges from a video into one MP4 file.
%
%   convert_mpg_range_to_mp4(inFile, ranges, outFile, contrast)
%
%   inFile   : path to the .mpg (or other readable) video
%   ranges   : N x 2 matrix [startFrame endFrame] (1 = first frame)
%   outFile  : path to output MP4 file
%   contrast : (optional) contrast factor, default 3
%
%   Example:
%       ranges = [100 500; 1000 1500; 2000 2500];
%       convert_mpg_range_to_mp4('rat.mpg', ranges, 'rat_selected.mp4')
    if nargin<4
    contrast = 3;       % default contrast gain
    end
    brightness = 100;     % brightness offset (0-255)

    if nargin<3
        [fpath,fname] = fileparts(inFile);
        outFile = fullfile(fpath,[fname '_selected.mp4']);
    end

    v = VideoReader(inFile);
    fps = v.FrameRate;
    if isempty(fps) || isnan(fps) || fps<=0
        fps = 30; % fallback if unknown
    end

    vw = VideoWriter(outFile,'MPEG-4');
    vw.FrameRate = fps;
    vw.Quality   = 95;
    open(vw);

    for r = 1:size(ranges,1)
        sFrame = ranges(r,1);
        eFrame = ranges(r,2);
        if sFrame>eFrame
            warning('Skipping range %d: start > end',r);
            continue;
        end

        fprintf('▶ Adding frames %d–%d\n', sFrame, eFrame);
        % Jump to starting frame
        v.CurrentTime = (sFrame-1)/fps;
        f = sFrame;
        while hasFrame(v) && f <= eFrame
            frame = readFrame(v);
            if size(frame,3)==1   % ensure RGB
                frame = repmat(frame,1,1,3);
            end
            frame2 = im2double(frame);
            % --- Adjust contrast and brightness ---
            frame2 = frame2 * contrast + brightness/255;
            frame2 = min(max(frame2,0),1);  % clip to valid range

            writeVideo(vw, im2uint8(frame2));
            f = f+1;
        end
    end

    close(vw);
    fprintf('✔ Saved combined clip: %s\n', outFile);
end

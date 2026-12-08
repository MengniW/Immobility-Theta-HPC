function [Decoded_Sequence,Decoded_Data,linear_pos,decode_sub_ratio,subsample_decode_index]=BAYESIAN_DECODING_8ARM1D_Continuous_byWindows_fast(Spike_Data,Field_Data,deseq,maze1d,Position_Transition,Position_Data,Time_Window,Time_Advance)

% BAYESIAN_DECODING_8ARM1D_Continuous_byWindows_fast.m
% -----------------------------------------------------------------------------
% Bayesian position decoding on the 8-arm maze over sliding time windows. For each
% window (a row of deseq, width Time_Window), the Poisson posterior over maze bins is
% computed from the place fields and spikes, with a one-step position-transition
% prior from the previous window (reset to uniform after a gap > 0.1 s). The peak bin
% is the decoded position. Only the previous posterior is kept, so Decoded_Data and
% linear_pos are returned empty.
%
% Inputs: Spike_Data (col 1 time, col 2 cell id, col 6 arm id), Field_Data, deseq
%   (window centers in col 1), maze1d (valid-bin mask in col 1, bin x,y in cols 2:3),
%   Position_Transition, Position_Data, Time_Window and Time_Advance (s).
% Outputs: Decoded_Sequence (windows with >= 1 spike): 1 time | 2:3 decoded xy |
%   4:5 actual xy | 6 spikes | 7 cells | 8 decoding error (cm) | 9 velocity |
%   10 match error | 19:26 spike counts per arm. decode_sub_ratio: fraction of
%   windows with >= 1 spike; subsample_decode_index: rows of deseq that were kept.
%
% Adapted from code by Brad E. Pfeiffer; modified by Mengni Wang.
% -----------------------------------------------------------------------------

if nargin<2
    error('ERROR! User must provide both a spike train and fields for the decoding analysis.')
end
if (max(Spike_Data(:,1))-min(Spike_Data(:,1)))<Time_Window,
    warning('The window of decoding is larger than the entirety of the provided spike data.')
end
if Time_Window<=0 || Time_Advance<=0 || length(Time_Window)>1 || length(Time_Advance)>1,
    error('The third and fourth inputs must not be a matrix and must have positive values.')
end
if max(Spike_Data(:,1))-min(Spike_Data(:,1))<0,
    error('The provided spike data does not span any time.')
end

Field_Data2=Field_Data;
if size(Field_Data,3)>1 %for two-dimensional fields
    for N=1:size(Field_Data2,3)
        Field=Field_Data2(:,:,N);
        Minimum=min(min(Field((Field>0))));
        if ~isempty(Minimum)
            if Minimum/10>0
                Field((Field<=0))=Minimum/10;
            else
                Field((Field<=0))=Minimum;
            end
        else
            Field(:)=1;
        end
        Field_Data2(:,:,N)=Field;
        clear Minimum;
        clear Field;
    end
elseif size(Field_Data,3)==1 %for one-dimensional fields
    for N=1:size(Field_Data2,2)
        Field=Field_Data2(:,N);
        Minimum=min(Field((Field>0)));
        if ~isempty(Minimum)
            if Minimum/10>0
                Field((Field<=0))=Minimum/10;
            else
                Field((Field<=0))=Minimum;
            end
        else
            Field(:)=1;
        end
        Field_Data2(:,N)=Field;
        clear Minimum;
        clear Field;
    end
end

if size(Field_Data,3)>1
    Field_Data20=Field_Data2;Field_Data2=[];
    for N=1:size(Field_Data,3)
        A=Field_Data20(:,:,N);
        Field_Data2(:,N)=A(:);
    end
    Field_Data2=Field_Data2(maze1d(:,1)>0,:);
end

maze1d_position=maze1d(maze1d(:,1)>0,2:3);
pospre0=ones(size(Position_Transition,1),1)/size(Position_Transition,1);

% Here is where the decoding actual happens
% Memory-efficient: only keep previous step's posterior instead of full matrix
prev_decoded=pospre0;
Decoded_Sequence=zeros(size(deseq,1),12);
decodespikenum=zeros(size(deseq,1),10);
for Line=1:size(deseq,1)
    Subset_Spike_Data=Spike_Data((Spike_Data(:,1)>=(deseq(Line,1)-Time_Window/2) & Spike_Data(:,1)<(deseq(Line,1)+Time_Window/2)),:);
    if size(Field_Data,3)>1
        if ~isempty(Subset_Spike_Data)
            decodespikenum(Line,:)=[size(Subset_Spike_Data,1),length(unique(Subset_Spike_Data(:,2))),histcounts(Subset_Spike_Data(:,6),[0.5:8.5])];
            Decoded_Matrix=prod(Field_Data2(:,Subset_Spike_Data(:,2)),2).*exp(-Time_Window*sum(Field_Data2,2));
            Divider=1;
            while isinf(max(Decoded_Matrix(:)))
                Divider=Divider*2;
                Decoded_Matrix=prod((Field_Data2(:,Subset_Spike_Data(:,2))/Divider),2).*exp(-Time_Window*sum((Field_Data2/Divider),2));
            end
            clear Divider;
        else
            Decoded_Matrix=exp(-Time_Window*sum(Field_Data2,2));
        end
        Decoded_Matrix((Decoded_Matrix<0))=0;
        if max(Decoded_Matrix)>0
            Decoded_Matrix=Decoded_Matrix/sum(Decoded_Matrix);
        end
        if Line==1 | (deseq(Line,1)-deseq(Line-1,1))>0.1
            pospre=pospre0;
        else
            pospre=prev_decoded;
        end
        Decoded_Matrix=Decoded_Matrix.*(Position_Transition'*pospre);
        if max(Decoded_Matrix)>0
            Decoded_Matrix=Decoded_Matrix/sum(Decoded_Matrix);
            [~,I]=max(Decoded_Matrix);Max_X_Position=maze1d_position(I,1);Max_Y_Position=maze1d_position(I,2);
        else
            Max_Y_Position=0;
            Max_X_Position=0;
        end
        Decoded_Sequence(Line,[1:3])=[deseq(Line,1),Max_X_Position,Max_Y_Position];
        prev_decoded=Decoded_Matrix;
    elseif size(Field_Data,3)==1
        Decoded_Matrix=prod(Field_Data2(:,Subset_Spike_Data(:,2)),2).*exp(-Time_Window*sum(Field_Data,2));
        Divider=1;
        while isinf(max(Decoded_Matrix))
            Divider=Divider*2;
            Decoded_Matrix=prod((Field_Data2(:,Subset_Spike_Data(:,2))/Divider),2).*exp(-Time_Window*sum((Field_Data/Divider),2));
        end
        clear Divider;
        Decoded_Matrix((Decoded_Matrix<0))=0;
        if max(max(Decoded_Matrix))>0
            Decoded_Matrix=Decoded_Matrix/sum(Decoded_Matrix);
        end
        if max(max(Decoded_Matrix))>0
            Max_Position=find(Decoded_Matrix==max(Decoded_Matrix),1,'first');
        else
            Max_Position=0;
        end
        Decoded_Sequence(Line,:)=[deseq(Line,1),Max_Position];
    end
end
ruler=Position_Data(:,1);template=Decoded_Sequence(:,1);[outputindex,error]=match(template,ruler,0);
Decoded_Sequence(:,[4:5,9:10])=[Position_Data(outputindex,[2:3,5]),error];
Decoded_Sequence(:,[6:7,19:26])=decodespikenum;
% below calculate decode error
Decoded_Sequence(:,8)=vecnorm(Decoded_Sequence(:,2:3)-Decoded_Sequence(:,4:5),2,2); % decode error
Decoded_Sequence0=Decoded_Sequence;
% below get linearized decoding
decode_sub_ratio=mean(Decoded_Sequence(:,6)>0);
ind=Decoded_Sequence(:,6)>0;
subsample_decode_index=find(ind);
Decoded_Sequence=Decoded_Sequence(ind,:);
Decoded_Data=[];
linear_pos=[];
end
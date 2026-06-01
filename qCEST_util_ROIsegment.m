function ROI = qCEST_util_ROIsegment(img_ADC,ROI,hdr_seg)

img_ROI = ROI.all;
[dx,dy,dz] = size(img_ROI);
if hdr_seg.thresh(1)<hdr_seg.thresh(2)
    thresh = [hdr_seg.thresh(1) hdr_seg.thresh(2)];
    target = 1;
else
    thresh = [hdr_seg.thresh(2) hdr_seg.thresh(1)];
    target = 2;
end

img_ADC = abs(img_ADC);
ADC_pts = img_ADC(img_ROI~=0);
ADC_pts(ADC_pts<=0) = [];

mean_ADC = mean(ADC_pts);
std_ADC = std(ADC_pts);
ADC_pts_new = ADC_pts;
ADC_pts_new(abs(ADC_pts-mean_ADC)>3*std_ADC) = [];
mean_ADC = mean(ADC_pts_new);

t = 1;

c_mean(t) = mean_ADC;
Control_ROI = zeros(size(ADC_pts));
%%% Adjust c_mean of the contralateral side by shrinking until stable
if target==1
    Control_ROI(ADC_pts/c_mean(t)>thresh(1)) = 1;
    Control_ROI(ADC_pts/c_mean(t)>thresh(2)) = 0;
else
    Control_ROI(ADC_pts/c_mean(t)<thresh(1)) = 1;
end
c_mean(t+1) = mean(ADC_pts(Control_ROI~=0));
t = t+1;

while c_mean(t)~=c_mean(t-1)
    if target==1
        Control_ROI(ADC_pts/c_mean(t)>thresh(1)) = 1;
        Control_ROI(ADC_pts/c_mean(t)>thresh(2)) = 0;
    else
        Control_ROI(ADC_pts/c_mean(t)<thresh(1)) = 1;
    end
    c_mean(t+1) = mean(ADC_pts(Control_ROI~=0));
    t = t+1;
end

%%%% What is going on here? seems to be adjusting the lower threshold
ROI_new = zeros(size(img_ROI));
a_thresh = 1;
while sum(ROI_new(:)==2)==0
    if target==1
        ROI_new(img_ROI~=0) = 2;
        ROI_new(img_ADC>thresh(1)*c_mean(t)/a_thresh) = 1;
    elseif target==2
        ROI_new(img_ROI~=0) = 1;
        ROI_new(img_ADC>thresh(1)*c_mean(t)*a_thresh) = 2;
    end
    a_thresh = a_thresh*0.9;
end

%%%%% Setting the CSF and zeroing out of bounds

ROI_new(img_ADC>thresh(2)*c_mean(t)) = 3;
ROI_new(img_ROI==0) = 0;
ROI_new(img_ADC<=0) = 0;

se = strel('disk',2);
se1 = strel('disk',4);

ROI.lesion = zeros(size(ROI_new));
ROI.brain = zeros(size(ROI_new));
ROI.contra = zeros(size(ROI_new));
ROI.CSF = zeros(size(ROI_new));

for z = 1:dz
    ROI_slice = ROI_new(:,:,z);
    if any(ROI_slice(:)~=0)
        norm_slice = ROI_slice;
        norm_slice(ROI_slice==3) = 0;
        [norm_slice,L] = bwlabel(norm_slice,4);
        for l = 1:L
            ROI_size(l) = sum(ROI_slice(norm_slice==l)~=0);
        end
        ROI_out = find(ROI_size<0.5*max(ROI_size));
        for r = 1:length(ROI_out)
            norm_slice(norm_slice==ROI_out(r)) = 0;
        end
        
        ROItight_slice = imfill(norm_slice~=0,"holes");
        ROIerode_slice = imerode(ROI_slice~=0,se1);
        ROIerode_slice(ROItight_slice~=0) = 0;
        [ROIerode_slice,L] = bwlabel(ROIerode_slice,4);
        for l = 1:L
            ROI_size(l) = sum(ROI_slice(ROIerode_slice==l)~=0);
        end
        ROI_out = find(ROI_size<hdr_seg.min_size);
        for r = 1:length(ROI_out)
            ROIerode_slice(ROIerode_slice==ROI_out(r)) = 0;
        end
        ROItight_slice(ROIerode_slice~=0) = 1;
        ROIall_slice = imfill(ROItight_slice~=0,"holes");
        CSF_slice = ROIall_slice-(norm_slice~=0);
        CSF_slice = imdilate(CSF_slice,se);
        [lesion_slice,L] = bwlabel(ROI_slice==2,4);
        for l = 1:L
            ROI_size(l) = sum(ROIall_slice(lesion_slice==l)~=0);
        end
        ROI_out = find((ROI_size<0.7*max(ROI_size)|ROI_size<hdr_seg.min_size));
        for r = 1:length(ROI_out)
            lesion_slice(lesion_slice==ROI_out(r)) = 0;
        end
        lesion_slice = (imfill(lesion_slice~=0,"holes"));
        contra_slice = zeros(size(lesion_slice));
        if max(ROI_size)<2*hdr_seg.min_size
            lesion_slice = contra_slice;
        end
        
        if ~isempty(find(lesion_slice))
            [I,J] = find(lesion_slice);
            s = regionprops(ROIall_slice~=0,'centroid','orientation','area');
            % Calculate slope and y-int of line perpendicular to reflection line
            slope = sin(pi()*s.Orientation/180)/cos(pi()*s.Orientation/180);
            perpSlope = -1/slope;
            intercept = s.Centroid(1,1) - slope.*s.Centroid(1,2);
            yInt = J - perpSlope.*I;
            % Find where each point (x,y) crosses the reflection line
            % These should all lie on the reflection line
            xintersect = (yInt-intercept)/(slope-perpSlope);
            yintersect = slope*xintersect + intercept;
            % Shift each (x,y) point to the origin and rotate 180 deg
            xs = I - xintersect; 
            ys = J - yintersect; 
            xr = xs * cos(pi) - ys * sin(pi); 
            yr = xs * sin(pi) + ys * cos(pi); 
            %shift back to original positions, but reflected.
            xFinal = xr + xintersect; 
            yFinal = yr + yintersect;        
            for x = 1:dx
                for y = 1:dy
                    if any((x-xFinal).^2+(y-yFinal).^2<0.5.^.5)
                        if lesion_slice(x,y)==0
                            contra_slice(x,y) = 1;
                        end
                    end
    %                 if slope*x+intercept<y
    %                     right_ROI(x,y,z) = 1;
    %                 end
    
                end
            end
        end
        contra_slice(ROIall_slice==0) = 0;
        contra_slice(CSF_slice~=0) = 0;
        
        ROI.brain(:,:,z) = ROIall_slice;
        ROI.contra(:,:,z) = contra_slice;
        ROI.lesion(:,:,z) = lesion_slice;
        ROI.CSF(:,:,z) = CSF_slice;
    end
    
end
    




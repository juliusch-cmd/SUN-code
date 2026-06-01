function [im_mean,im_std] = imgmean_all_JJC(img,mask)

img_pts = img(mask~=0);
img_pts(isnan(img_pts)) = [];
img_pts(~isfinite(img_pts)) = [];
img_pts(imag(img_pts)~=0) = [];
% img_pts(img_pts<=0) = [];
if isempty(img_pts(:))
    im_mean = 0;
    im_std = 0;
else
    im_mean = mean(img_pts(:));
    im_std = std(img_pts(:));
end

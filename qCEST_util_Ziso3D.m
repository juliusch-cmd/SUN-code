function [Z_iso,Z_bfit,B] = qCEST_util_Ziso3D(Z_map,trend_img,trend_mask,mask)

se = strel('disk',3);
trend_mask = imerode(trend_mask,se);


Y0_0 = Z_map(trend_mask~=0);
X2 = squeeze(trend_img(:,:,:,2));
X2_0 = X2(trend_mask~=0);

X1 = squeeze(trend_img(:,:,:,1));
X1_0 = X1(trend_mask~=0);

X1_0(isnan(Y0_0)) = [];
X2_0(isnan(Y0_0)) = [];
Y0_0(isnan(Y0_0)) = [];

X2_0(isnan(X1_0)) = [];
Y0_0(isnan(X1_0)) = [];
X1_0(isnan(X1_0)) = [];

X1_0(isnan(X2_0)) = [];
Y0_0(isnan(X2_0)) = [];
X2_0(isnan(X2_0)) = [];

X = [ones(size(X1_0)) X1_0 X2_0 X1_0.*X2_0];
B = (X'*X)^(-1)*X'*Y0_0;
error = sum(abs(X*B-Y0_0));

pad = 3;

for n = 1:(2*pad+1)^2
    X1 = squeeze(trend_img(:,:,:,1));
    trend_mask2 = zeros(size(trend_mask));
    r = rem(n,2*pad+1);
    q = ceil(n/(2*pad+1))-1;
    trend_mask2(1+pad:end-pad,1+pad:end-pad,:) = trend_mask(1+r:end-(2*pad-r),1+q:end-(2*pad-q),:);
    X1_0 = X1(trend_mask2~=0);
    Y0_0n = Y0_0;
    X2_0n = X2_0;



    X1_0(isnan(Y0_0)) = [];
    X2_0n(isnan(Y0_0)) = [];
    Y0_0n(isnan(Y0_0)) = [];

    X2_0n(isnan(X1_0)) = [];
    Y0_0n(isnan(X1_0)) = [];
    X1_0(isnan(X1_0)) = [];

    X1_0(isnan(X2_0n)) = [];
    Y0_0n(isnan(X2_0n)) = [];
    X2_0n(isnan(X2_0n)) = [];

    X = [ones(size(X1_0)) X1_0 X2_0n X1_0.*X2_0n];
    Bn = (X'*X)^(-1)*X'*Y0_0n;
    if sum(abs(X*Bn-Y0_0n))<error
        error = sum(abs(X*Bn-Y0_0n));
        B = Bn;
    end
end




[dx,dy,dz] = size(mask);
Z_bfit = zeros(dx,dy,dz);

for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if mask(x,y,z)~=0
                Z_bfit(x,y,z) = sum([1;trend_img(x,y,z,1);trend_img(x,y,z,2);trend_img(x,y,z,1)*trend_img(x,y,z,2)].*B);
            end
        end
    end
end




Z_map(mask==0) = 0;
Z_bfit(mask==0) = 0;
Z_iso = (Z_map-Z_bfit);
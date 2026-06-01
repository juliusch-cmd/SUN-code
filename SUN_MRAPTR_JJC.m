function SUN_MRAPTR_JJC(path,im,roi)

[dx,dy,dz] = size(im.APT);
img_MRAPTR = zeros(dx,dy,dz);
img_dMRAPTR = zeros(dx,dy,dz);
img_fit = zeros(dx,dy,dz);

for z = 1:dz
    im_T1 = squeeze(im.T1(:,:,z));
    im_APT = squeeze(im.APT(:,:,z));
    im_MMTR = squeeze(im.MMTR(:,:,z));
    T1 = im_T1(squeeze(roi.left(:,:,z))==1);
    APT = im_APT(squeeze(roi.left(:,:,z))==1);
    MMTR = im_MMTR(squeeze(roi.left(:,:,z))==1);
    
    
    R1 = 1./T1;
    MTRasym = APT;
    pts_remove = zeros(size(R1));
    
    pts_remove(isnan(R1+MMTR+MTRasym)) = 1;
    pts_remove(~isfinite(R1+MMTR+MTRasym)) = 1;
    pts_remove(R1<1/3) = 1;
    pts_remove(R1>2) = 1;
    pts_remove(MMTR>.5*100) = 1;

    R1(pts_remove==1) = [];
    MMTR(pts_remove==1) = [];
    MTRasym(pts_remove==1) = [];
    
    y = R1.*MTRasym;
    
    % X = [ones(size(R1)) R1 MMTR R1.*MMTR];
    X = [R1 MMTR R1.*MMTR];
    
    b = robustfit(X,y);
    
    im_R1 = 1./im_T1;
    im_R1(im_T1==0) = 0;

    
    
    MRAPTR_slice= im_APT./im_T1;
    % MRAPTR_slice(roi.mask(:,:,z)==0)=0;
    dMRAPTR_slice= MRAPTR_slice -(b(1)+b(2).*im_R1 +b(3).*im_MMTR +b(4).*im_MMTR .*im_R1);
    dMRAPTR_slice(roi.mask(:,:,z)==0)=0;
    MRAPTR_slice(roi.mask(:,:,z)==0)=0;
    img_fit(:,:,z) = b(1)+b(2).*im_R1 +b(3).*im_MMTR +b(4).*im_MMTR .*im_R1;
    MRAPTR_slice(isnan(MRAPTR_slice))=0;
    MRAPTR_slice(~isfinite(MRAPTR_slice))=0;
    dMRAPTR_slice(isnan(dMRAPTR_slice))=0;
    dMRAPTR_slice(~isfinite(dMRAPTR_slice))=0;
    img_MRAPTR(:,:,z) = MRAPTR_slice;
    img_dMRAPTR(:,:,z) = dMRAPTR_slice;
    % x1fit = linspace(min(R1),max(R1),20);
    % x2fit = linspace(min(MMTR),max(MMTR),20);
    % [X1FIT,X2FIT] = meshgrid(x1fit,x2fit);
    % YFIT = b(1) + b(2)*X1FIT + b(3)*X2FIT+b(4).*X1FIT.*X2FIT;
    % figure;hold on
    % mesh(X1FIT,X2FIT,YFIT)
    % scatter3(R1,MMTR,y,'filled')
    % xlabel('R1')
    % ylabel('MMTR')
end
aedes_write_nifti(img_MRAPTR,[path,'MRAPTR.nii']);
aedes_write_nifti(img_fit,[path,'MRAPT_fit.nii']);
aedes_write_nifti(img_dMRAPTR,[path,'dMRAPTR.nii']);
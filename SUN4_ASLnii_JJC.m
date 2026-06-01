function SUN4_ASLnii_JJC(param_path,img_path,filenum,mask)

image = aedes_read_nifti([img_path,'rMC_',num2str(filenum),'.nii.gz']);
img = double(squeeze(image.FTDATA));
img = img(end:-1:1,end:-1:1,:,:);
% img = permute(squeeze(image),[2 1 3 4]);

method = readBrukerParamFile([param_path,num2str(filenum),'/method']);
% img_S0 = squeeze(img(:,:,:,1));
% thr = max(img_S0(:)).*thresh;
% [dx,dy,dz,dt] = size(img);

ASL_img = 100*(img(:,:,:,2)-img(:,:,:,1))./img(:,:,:,1);
ASL_img(mask==0) = 0;



aedes_write_nifti(ASL_img,strcat(img_path,'ASL_map.nii'));


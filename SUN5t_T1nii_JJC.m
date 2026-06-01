function Z = SUN5t_T1nii_JJC(param_path,img_path,filenum,mask)

image = aedes_read_nifti([img_path,'img',num2str(filenum),'.nii']);
img = double(squeeze(image.FTDATA));
% img = img(end:-1:1,end:-1:1,:,:);
Z.data.T.T1_raw = img;

method = readBrukerParamFile([param_path,num2str(filenum),'/method']);
Z.hdr.T.TI_s = method.SUN_Inversion/1000;
Z.data.masks.all = mask;

Z = qCEST_qfcn_T1mapping(Z,img_path);
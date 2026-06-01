function SUN_uncat_mot_2D(path,output,files)

img_all = aedes_read_nifti([path,output,'/img_all_reg.nii']);
img_all = double(img_all.FTDATA);
dt_all = 0;
prefix = 'img';
suffix = '.nii';

for n = 1:length(files)
    % img = aedes_read_nifti([path,output,'rimg'num2str(files(n)),'/pdata/1/2dseq']);
    img  = aedes_read_nifti([path,output,'/',prefix,num2str(files(n)),suffix]);
    % [image, Visu] = readBruker2dseq([path,num2str(files(n)),'/pdata/1/2dseq'], readBrukerParamFile([path,num2str(files(n)),'/pdata/1/visu_pars']));
    dt = size((img.FTDATA),4);
    im(:,:,1,1:dt) = img_all(:,:,:,dt_all+1:dt_all+dt);
    im(:,:,2,1:dt) = img_all(:,:,:,dt_all+1:dt_all+dt);
    im(:,:,3,1:dt) = img_all(:,:,:,dt_all+1:dt_all+dt);
    aedes_write_nifti(im,[path,output,'/MC_',num2str(files(n)),'.nii']);
    dt_all = dt_all+dt;
    clear im
end
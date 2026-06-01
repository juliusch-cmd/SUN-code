function SUN_concat_mot(path,prefix,suffix,files)

img  = aedes_read_nifti([path,'/',prefix,num2str(files(1)),suffix]);
img_all = img.FTDATA;
for n = 2:length(files)
    img  = aedes_read_nifti([path,'/',prefix,num2str(files(n)),suffix]);
    dt1 = size(img_all,4);dz1 = size(img_all,3);
    if size(img.FTDATA,3)==dz1
        dt2 = size(img.FTDATA,4);
        im = img.FTDATA;
    else
        dt2 = size(img.FTDATA,3);
        im = img.FTDATA;
        im = permute(im,[1 2 4 3]);
    end

    img_all(:,:,:,dt1+1:dt1+dt2) = im;
    clear im
end

aedes_write_nifti(img_all,[path,'/img_all.nii']);
function img_correct = SUN_correction_JJC(img_path,files,offsets,thresh)


img = aedes_read_nifti([img_path,files.input,'.nii']);
img = img.FTDATA;
B0_img = aedes_read_nifti([img_path,files.B0,'.nii']);
B0_img = B0_img.FTDATA;
S0_img = aedes_read_nifti([img_path,files.S0,'.nii']);
S0_img = S0_img.FTDATA;

[dx,dy,dz,dt] = size(img);
img_correct = zeros(dx,dy,dz,length(offsets.target));

for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if S0_img(x,y,z)>thresh*max(S0_img(:))
                img_correct(x,y,z,:) = interp1(qCEST_util_vec(offsets.freq-B0_img(x,y,z)),qCEST_util_vec(squeeze(img(x,y,z,:))),qCEST_util_vec(offsets.target));
            end
        end
    end
end

img_correct(isnan(img_correct))=0;
img_correct(~isfinite(img_correct))=0;

aedes_write_nifti(img_correct,[img_path,files.output,'.nii']);
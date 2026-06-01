function SUN4_ADC2dseq_JJC(param_path,filenum,mask)

[image, Visu] = readBruker2dseq([param_path,num2str(filenum),'/pdata/1/2dseq'], readBrukerParamFile([param_path,num2str(filenum),'/pdata/1/visu_pars']));

img = permute(squeeze(image),[2 1 3 4]);

method = readBrukerParamFile([param_path,num2str(filenum),'/method']);
B_val = method.SUN_Diff_B;

img_S0 = squeeze(img(:,:,:,1));
% thr = max(img_S0(:)).*thresh;
[dx,dy,dz,dt] = size(img);
if ndims(mask)==2
    msk = zeros(size(img_S0));
    msk(img_S0>max(img_S0(:)).*mask) = 1;
else
    msk = mask;
end

mask = msk;
ADC_img = zeros(dx,dy,dz);

for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if mask(x,y,z)==1
                Z = squeeze(img(x,y,z,:)./img_S0(x,y,z));
                [Ys, b0, b1] = A_LinearFitting(log(Z),B_val./1000);
                ADC_img(x,y,z) = -b1;
            end
        end
    end
end

aedes_write_nifti(ADC_img,strcat(param_path,'ADC_map2.nii'));


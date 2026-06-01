function [B1_calib] = SUN_B1calib_JJC(path,filenum,thresh)

[image, Visu] = readBruker2dseq([path,num2str(filenum),'/pdata/1/2dseq'], readBrukerParamFile([path,num2str(filenum),'/pdata/1/visu_pars']));

img = permute(squeeze(image),[2 1 3 4]);

method = readBrukerParamFile([path,num2str(filenum),'/method']);
B1_val = method.SUN_B1FlipAngle;

img_S0 = squeeze(img(:,:,:,1));
thr = max(img_S0(:)).*thresh;
[dx,dy,dz,dt] = size(img);

B1_img = zeros(dx,dy,dz);
mdl = fittype('abs(cos(a.*pi()*x./180))','indep','x');

for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if img_S0(x,y,z)>thr
                Z = squeeze(img(x,y,z,2:end))./img_S0(x,y,z);
                fittedmdl = fit(B1_val.',Z,mdl,'StartPoint', 1);
                B1_img(x,y,z) = fittedmdl.a;
            end
        end
    end
end

aedes_write_nifti(B1_img,strcat(path,'B1_map.nii'));
[B1_calib,im_std] = imgmean_all_JJC(B1_img,squeeze(img_S0>thr));


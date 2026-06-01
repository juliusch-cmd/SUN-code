function SUN_BrukerADCnii_JJC(param_path,img_path,filenum,thresh)

image = aedes_read_nifti([img_path,'rimg',num2str(filenum),'.nii.gz']);
img = squeeze(image.FTDATA);
img = img(end:-1:1,end:-1:1,:,:);
% img = permute(squeeze(image),[2 1 3 4]);

method = readBrukerParamFile([param_path,num2str(filenum),'/method']);
B_val = method.PVM_DwBvalEach;

img_S0 = squeeze(img(:,:,:,1));
thr = max(img_S0(:)).*thresh;
[dx,dy,dz,dt] = size(img);

ADC_img = zeros(dx,dy,dz);

for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if img_S0(x,y,z)>thr
                Z = squeeze(img(x,y,z,2:end)./img_S0(x,y,z));
                [Ys, b0, b1] = A_LinearFitting(log(Z),B_val./1000);
                ADC_img(x,y,z) = -b1;
            end
        end
    end
end

aedes_write_nifti(ADC_img,strcat(img_path,'Dti_ADC.nii'));


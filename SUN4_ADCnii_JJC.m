function Z = SUN4_ADCnii_JJC(param_path,img_path,filenum,Z)

image = aedes_read_nifti([img_path,'rMC_',num2str(filenum),'.nii.gz']);
img = double(squeeze(image.FTDATA));
image = aedes_read_nifti([img_path,'MC_',num2str(filenum),'.nii']);
img_cut = squeeze(image.FTDATA)==0;
if isfield(Z.data.masks,'idx')
    if Z.data.masks.idx==2
        img = img(end:-1:1,end:-1:1,:,:);
        img_cut = img_cut(end:-1:1,end:-1:1,:,:);
    end
end

mask = Z.data.masks.all;

method = readBrukerParamFile([param_path,num2str(filenum),'/method']);
B_val = method.SUN_Diff_B;

img_S0 = squeeze(img(:,:,:,1));
% thr = max(img_S0(:)).*thresh;
[dx,dy,dz,dt] = size(img);

ADC_img = zeros(dx,dy,dz);

for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if mask(x,y,z)>0&&sum(img_cut(x,y,z,:))<dt-1
                Zspec = squeeze(img(x,y,z,:)./img_S0(x,y,z));
                B_val_x = B_val;
                B_val_x(img_cut(x,y,z,:)~=0) = [];
                Zspec(img_cut(x,y,z,:)~=0) = [];
                [Ys, b0, b1] = A_LinearFitting(log(Zspec),B_val_x./1000);
                ADC_img(x,y,z) = -b1;
            end
        end
    end
end

aedes_write_nifti(ADC_img,strcat(img_path,'ADC_map.nii'));
Z.data.DWI.ADC = ADC_img;


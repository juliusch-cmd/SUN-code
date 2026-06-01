function SUN_T1nii_JJC(param_path,img_path,filenum,thresh)

image = aedes_read_nifti([img_path,'rimg',num2str(filenum),'.nii.gz']);
img = squeeze(image.FTDATA);
img = img(end:-1:1,end:-1:1,:,:);
% img = permute(squeeze(image),[2 1 3 4]);

method = readBrukerParamFile([param_path,num2str(filenum),'/method']);
TI_val = method.SUN_Inversion./1000;

img_S0 = squeeze(img(:,:,:,1));
thr = max(img_S0(:)).*thresh;
[dx,dy,dz,dt] = size(img);

T1_img = zeros(dx,dy,dz);
mdl = fittype('abs(b*(1-c*exp(-x/a)))','indep','x');

for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if img_S0(x,y,z)>thr
                Z = squeeze(img(x,y,z,:)./img_S0(x,y,z));                
                fittedmdl = fit(TI_val.',Z,mdl,'StartPoint', [2 1 2], 'Lower', [0.1 0.1 0.1], 'Upper',[5 3 3]);
                T1_img(x,y,z) = fittedmdl.a;
            end
        end
    end
end

aedes_write_nifti(T1_img,strcat(img_path,'T1_map',num2str(filenum),'.nii'));


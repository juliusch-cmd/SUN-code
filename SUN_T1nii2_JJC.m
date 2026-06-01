function SUN_T1nii2_JJC(param_path,img_path,filenum,mask)

image = aedes_read_nifti([img_path,'X',num2str(filenum),'P1.nii']);
img = double(squeeze(image.FTDATA));
img = img(end:-1:1,end:-1:1,:,:);
% img = permute(squeeze(image),[2 1 3 4]);

method = readBrukerParamFile([param_path,num2str(filenum),'/method']);
TI_val = method.SUN_Inversion;

img_S0 = squeeze(img(:,:,:,1));
% thr = max(img_S0(:)).*thresh;
[dx,dy,dz,dt] = size(img);

T1_img = zeros(dx,dy,dz);
mdl = fittype('abs(b*(1-c*exp(-x/a)))','independent','x');

for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if mask(x,y,z)>0
                TI = TI_val.';
                Z = (squeeze(img(x,y,z,:)./max(img(x,y,z,:))));
                TI(isnan(Z)) = [];
                Z(isnan(Z)) = [];
                TI(~isfinite(Z)) = [];
                Z(~isfinite(Z)) = [];
                Z = qCEST_util_vec(Z);
                TI = qCEST_util_vec(TI);
                fittedmdl = fit(TI.',Z.',mdl,'StartPoint', [1500 1.5 2], 'Lower', [100 0.1 1], 'Upper',[8000 2 3]);
                T1_img(x,y,z) = fittedmdl.a;
            end
        end
    end
end

aedes_write_nifti(T1_img./1000,strcat(img_path,'T1_map',num2str(filenum),'.nii'));


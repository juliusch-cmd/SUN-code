function T1_map = SUN_T1mat2D_JJC(param_path,img,filenum,mask)



method = readBrukerParamFile([param_path,num2str(filenum),'/method']);
TI_val = method.SUN_Inversion;

img_S0 = squeeze(img(:,:,1));
% thr = max(img_S0(:)).*thresh;
[dx,dy,dt] = size(img);

T1_img = zeros(dx,dy);
mdl = fittype('abs(b*(1-c*exp(-x/a)))','independent','x');

for x = 1:dx
    for y = 1:dy
        if mask(x,y)>0
            TI = TI_val.';
            Z = (squeeze(img(x,y,:)./max(img(x,y,:))));
            TI(isnan(Z)) = [];
            Z(isnan(Z)) = [];
            TI(~isfinite(Z)) = [];
            Z(~isfinite(Z)) = [];
            Z = qCEST_util_vec(Z);
            TI = qCEST_util_vec(TI);
            fittedmdl = fit(TI.',Z.',mdl,'StartPoint', [1500 1.5 2], 'Lower', [100 0.1 1], 'Upper',[8000 2 3]);
            T1_img(x,y) = fittedmdl.a;
            
        end
    end
end

aedes_write_nifti(T1_img./1000,strcat(param_path,'T1_map',num2str(filenum),'.nii'));

T1_map = T1_img./1000;


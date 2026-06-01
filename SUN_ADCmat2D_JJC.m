function ADC_img = SUN_ADCmat2D_JJC(param_path,img,filenum,mask)



method = readBrukerParamFile([param_path,num2str(filenum),'/method']);
% B_val = method.PVM_DwBvalEach;
B_val = method.SUN_Diff_B;

img_S0 = squeeze(img(:,:,1));
% thr = max(img_S0(:)).*thresh;
[dx,dy,dt] = size(img);

ADC_img = zeros(dx,dy);

for x = 1:dx
    for y = 1:dy
        if mask(x,y)~=0
            Z = squeeze(img(x,y,1:end)./img_S0(x,y));
            [Ys, b0, b1] = A_LinearFitting(log(Z),B_val./1000);
            ADC_img(x,y) = -(b1);
        end
    end
end

aedes_write_nifti(ADC_img,strcat(param_path,'Dti_ADC.nii'));


function T2_map = SUN2_T2mat2D_JJC(param_path,img,filenum,mask)


method = readBrukerParamFile([param_path,num2str(filenum),'/method']);
TE = method.SUN_EchoTime ; 
img_S0 = squeeze(img(:,:,1));
% thr = max(img_S0(:)).*thresh;
[dx,dy,dt] = size(img);

T2_img = zeros(dx,dy);

for x = 1:dx
    for y = 1:dy
        if mask(x,y)>0
            Z = squeeze(img(x,y,:)./img_S0(x,y));
            [Ys, b0, b1] = A_LinearFitting(log(Z),TE./1000);
            T2_img(x,y) = -1000/b1;
        end
    end
end

aedes_write_nifti(T2_img,strcat(param_path,'T2_map.nii'));

T2_map = T2_img;


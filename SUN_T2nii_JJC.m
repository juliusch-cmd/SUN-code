function SUN_T2nii_JJC(param_path,img_path,filenum,thresh)

image = aedes_read_nifti([img_path,'rimg',num2str(filenum),'.nii.gz']);
img = squeeze(image.FTDATA);
img = img(end:-1:1,end:-1:1,:,:);
% img = permute(squeeze(image),[2 1 3 4]);

method = readBrukerParamFile([param_path,num2str(filenum),'/method']);
TE = method.SUN_EchoTime ; 
img_S0 = squeeze(img(:,:,:,1));
thr = max(img_S0(:)).*thresh;
[dx,dy,dz,dt] = size(img);

T2_img = zeros(dx,dy,dz);

for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if img_S0(x,y,z)>thr
                Z = squeeze(img(x,y,z,:)./img_S0(x,y,z));
                [Ys, b0, b1] = A_LinearFitting(log(Z),TE./1000);
                T2_img(x,y,z) = -1000/b1;
            end
        end
    end
end

aedes_write_nifti(T2_img,strcat(img_path,'T2_map.nii'));


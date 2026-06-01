function Z = SUN4_T2nii_JJC(param_path,img_path,filenum,Z)

image = aedes_read_nifti([img_path,'rMC_',num2str(filenum),'.nii.gz']);
img = squeeze(image.FTDATA);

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
TE = method.SUN_EchoTime ; 
img_S0 = squeeze(img(:,:,:,1));
% thr = max(img_S0(:)).*thresh;
[dx,dy,dz,dt] = size(img);

T2_img = zeros(dx,dy,dz);
h = waitbar(0,'Fitting T2...');
for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if mask(x,y,z)>0&&sum(img_cut(x,y,z,:))<dt-1
                Zspec = squeeze(img(x,y,z,:)./img_S0(x,y,z));
                X_TE = TE;
                X_TE(img_cut(x,y,z,:)~=0) = [];
                Zspec(img_cut(x,y,z,:)~=0) = [];

                [Ys, b0, b1] = A_LinearFitting(log(Zspec),X_TE./1000);
                T2_img(x,y,z) = -1000/b1;
            end
        end
    end
    waitbar(x/dx,h,['Fitting T2 ',num2str(round(x/dx*100)),'% completed...']);
    drawnow;
end
close(h)

aedes_write_nifti(T2_img,strcat(img_path,'1_T2_map.nii'));
Z.data.T.T2_ms = T2_img;

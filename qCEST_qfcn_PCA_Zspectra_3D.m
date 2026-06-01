function A_PCA_Zspectra_3D(path,img_ROI,img,output_file)



% img_ROI = aedes_read_nifti(strcat(path,ROI_file));
% img_ROI = img_ROI.FTDATA;

% img = aedes_read_nifti(strcat(path,spectra_file));
% img = img.FTDATA;

[dx,dy,dz,df] = size(img);

m = sum(img_ROI(:)>0);

img_d = zeros(dx,dy,dz,df);

C = zeros(df,m);
C_coord = zeros(3,m);
dm = 1;


for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if img_ROI(x,y,z)>0
                C(:,dm) = squeeze(img(x,y,z,:)).';
                C_coord(:,dm) = [x y z];
                dm = dm+1;
                
            end
        end
    end
end

cC = cov(C.');

[Q,D] = eig(cC);

Z_mean = mean(C,2);

[coeff,score,latent] = pca(C.');
figure;
plot(log(latent))

Z_matrix = zeros(size(C));

k = 20;

for n = 1:m
    Z_voxel = Z_mean;
    Z_orth = C(:,n)-Z_mean;
    Z_voxel = Z_voxel.';
    Z_orth = Z_orth.';
    for i = 1:k
        Z_voxel = Z_voxel + Z_orth*coeff(:,i)*coeff(:,i)';
    end
    Z_matrix(:,n) = Z_voxel;
    
    img_d(C_coord(1,n),C_coord(2,n),C_coord(3,n),:) = Z_voxel;
end

aedes_write_nifti(img_d,strcat(path,output_file),'FileType',0);
function Z = qCEST_qfcn_PCA(Z,output_path)

hdr_names = fieldnames(Z.data.CEST);

for j = 1:length(hdr_names)
    if length(hdr_names)==1
        j_output_path = output_path;
    else
        mkdir(output_path,hdr_names{j});
        j_output_path = [output_path,'/',hdr_names{j},'/'];
    end


    img = Z.data.CEST.(hdr_names{j}).Zapp_raw;
    mask = Z.data.masks.all;
    aedes_write_nifti(img,strcat(j_output_path,'0_Zapp_raw.nii'));
    m = sum(mask(:)>0);
    k = 50;
    
    if ndims(mask)==2
        [dx,dy,df] = size(img);
        img_d = zeros(dx,dy,df);
        C_coord = zeros(2,m);
        C = zeros(df,m);
        dm = 1;
        for x = 1:dx
            for y = 1:dy            
                if mask(x,y)>0
                    C(:,dm) = squeeze(img(x,y,:)).';
                    C_coord(:,dm) = [x y];
                    dm = dm+1;                
                end            
            end
        end
        cC = cov(C.');
        [Q,D] = eig(cC);
        Z_mean = mean(C,2);
        [coeff,score,latent] = pca(C.');
        % figure;
        % plot(log(latent))
        Z_matrix = zeros(size(C));
        for n = 1:m
            Z_voxel = Z_mean;
            Z_orth = C(:,n)-Z_mean;
            Z_voxel = Z_voxel.';
            Z_orth = Z_orth.';
            for i = 1:k
                Z_voxel = Z_voxel + Z_orth*coeff(:,i)*coeff(:,i)';
            end
            Z_matrix(:,n) = Z_voxel;    
            img_d(C_coord(1,n),C_coord(2,n),:) = Z_voxel;
        end
    elseif ndims(mask)==3
        [dx,dy,dz,df] = size(img);
        img_d = zeros(dx,dy,dz,df);
        C_coord = zeros(3,m);
        C = zeros(df,m);
        dm = 1;
        for x = 1:dx
            for y = 1:dy
                for z = 1:dz
                    if mask(x,y,z)>0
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
        % figure;
        % plot(log(latent))
        Z_matrix = zeros(size(C));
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
    end
    
    Z.data.CEST.(hdr_names{j}).Zapp_pca = img_d;
    aedes_write_nifti(img_d,strcat(j_output_path,'2_Zapp_pca.nii'));
end
function Z = qCEST_qfcn_T1mapping(Z,output_path)

img = double(Z.data.T.T1_raw);
TI_val = Z.hdr.T.TI_s;
mask = Z.data.masks.all;
mdl = fittype('abs(b*(1-c*exp(-x/a)))','indep','x');
h = waitbar(0,'Fitting T1...');

scaling_factor = 100000;

if ndims(img)==4
    img_S0 = squeeze(img(:,:,:,1));
    [dx,dy,dz,dt] = size(img);
    T1_img = zeros(dx,dy,dz);

    for x = 1:dx
        for y = 1:dy
            for z = 1:dz
                if mask(x,y,z)>0
                    Zs = scaling_factor*squeeze(img(x,y,z,:)./img_S0(x,y,z));                
                    fittedmdl = fit(TI_val.',Zs,mdl,'StartPoint', [2.8 scaling_factor 2], 'Lower', [1.0 0.1 1.99], 'Upper',[5 3*scaling_factor 2.01],'Robust','Bisquare');
                    T1_img(x,y,z) = fittedmdl.a;
                end
            end
        end
        waitbar(x/dx,h,['Fitting T1 ',num2str(round(x/dx*100)),'% completed...']);
        drawnow;
    end
elseif ndims(img)==3
    img_S0 = squeeze(img(:,:,1));
    [dx,dy,dt] = size(img);
    T1_img = zeros(dx,dy);

    for x = 1:dx
        for y = 1:dy
            if mask(x,y)>0
                Zs = double(squeeze(img(x,y,:)./img_S0(x,y)));                
                fittedmdl = fit(TI_val.',Zs,mdl,'StartPoint', [2 1 2], 'Lower', [0.1 0.1 0.1], 'Upper',[5 3 3]);
                T1_img(x,y) = fittedmdl.a;
            end
        end
        waitbar(x/dx,h,['Fitting T1 ',num2str(round(x/dx*100)),'% completed...']);
        drawnow;
    end
end
close(h)
aedes_write_nifti(T1_img,strcat(output_path,'3a_T1map.nii'));
mask(T1_img==0) = 0;
Z.data.masks.all = mask;
Z.data.T.T1_s = T1_img;


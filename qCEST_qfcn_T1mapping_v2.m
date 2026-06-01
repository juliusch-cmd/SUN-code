function Z = qCEST_qfcn_T1mapping_v2(Z,output_path)

img = double(Z.data.T.T1_raw);
if isfield(Z.data.masks,'idx')
    if Z.data.masks.idx==2
        img = img(end:-1:1,end:-1:1,:,:);
    end
end
TI_val = Z.hdr.T.TI_s;
mask = Z.data.masks.all;
mdl = fittype('abs(b*(1-c*exp(-x/a)))','indep','x');
h = waitbar(0,'Fitting T1...');
p = gcp('nocreate');
if isempty(p)
    parpool(4, 'IdleTimeout', Inf);
else
    % p.NumWorkers = 4;
    p.IdleTimeout = Inf;
end

% scaling_factor = 100000;

if ndims(img)==4
    img_S0 = squeeze(img(:,:,:,1));
    [dx,dy,dz,dt] = size(img);
    T1_img = zeros(dx,dy,dz);
    for z = 1:dz
        [Zs_mean,Zs_std] = qCEST_util_MeanOutImg(squeeze(img(:,:,z,:)),squeeze(mask(:,:,z)));
        slice_delay = (find(z-1==Z.hdr.T.T1_slc_order)-1)*Z.hdr.T.T1_pId;                    
        fittedmdl_tot = fit(TI_val.'+slice_delay,Zs_mean.',mdl,'StartPoint', [2.8 Zs_mean(1) 1.3], 'Lower', [1.0 .7*Zs_mean(1) 0.1], 'Upper',[5 5*Zs_mean(1) 2.5]);
        inversion_efficiency(z) = fittedmdl_tot.c;
    end

    parfor x = 1:dx
        for y = 1:dy
            for z = 1:dz
                if mask(x,y,z)>0&&img_S0(x,y,z)>0                    
                    Zs = squeeze(img(x,y,z,:));  
                    % [min_Zs,idx_Zs] = min(Zs);
                    % Zs(1:idx_Zs) = -Zs(1:idx_Zs);
                    
                    slice_delay = (find(z-1==Z.hdr.T.T1_slc_order)-1)*Z.hdr.T.T1_pId;
                    fittedmdl = fit(TI_val.'+slice_delay,Zs,mdl,'StartPoint', [2.8 img_S0(x,y,z) mean(inversion_efficiency)], 'Lower', [1.0 .7*img_S0(x,y,z) 0.99*mean(inversion_efficiency)], 'Upper',[5 5*img_S0(x,y,z) 1.01*mean(inversion_efficiency)]);
                    T1_img(x,y,z) = fittedmdl.a;
                end
            end
        end
        % waitbar(x/dx,h,['Fitting T1 ',num2str(round(x/dx*100)),'% completed...']);
        % drawnow;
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
        % waitbar(x/dx,h,['Fitting T1 ',num2str(round(x/dx*100)),'% completed...']);
        % drawnow;
    end
end
close(h)
aedes_write_nifti(T1_img,strcat(output_path,'3a_T1map.nii'));
mask(T1_img==0) = 0;
Z.data.masks.all = mask;
Z.data.T.T1_s = T1_img;


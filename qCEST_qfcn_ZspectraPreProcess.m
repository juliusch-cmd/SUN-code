function Z = qCEST_qfcn_ZspectraPreProcess(Z,output_path)

hdr_names = fieldnames(Z.data.CEST);

for j = 1:length(hdr_names)
    if length(hdr_names)==1
        j_output_path = output_path;
    else
        j_output_path = [output_path,'/',hdr_names{j},'/'];
    end

    img = Z.data.CEST.(hdr_names{j}).Zapp_pca;
    offsets = Z.hdr.CEST.(hdr_names{j}).offsets_ppm;
    mask = Z.data.masks.all;
    acq.T1 = 1;
    acq.B0 = Z.hdr.acq.(hdr_names{j}).B0_T;
    B1 = Z.hdr.CEST.(hdr_names{j}).B1_uT;
    
    interp_opts.csaps_smooth = 1;interp_opts.interp_pnts = 1;
    freq.freq = offsets;
    o = offsets;
    o(abs(offsets)>1.5) = [];
    freq.fit = o;
    zfit.start = [.97 B1*sqrt(90)/acq.B0 0];zfit.fit_model = 'Lorentzian';zfit.lb = [0.7 0.1 -2];zfit.ub = [1 20 2];
    h = waitbar(0,'Fitting dB0...');
        
    % [paramss]=qCEST_qfcn_IDEAL(img_data,mask,freq,start,acq,interp_opts,zfit.fit_model,bnds);

    if ndims(mask)==3
        img_S0 = squeeze(img(:,:,:,1));
        [dx,dy,dz,dt] = size(img);
        
        B0_img = zeros(dx,dy,dz);
        rsq_img = zeros(dx,dy,dz);
        WASSR_fit = zeros(dx,dy,dz,dt-1);
        WASSR_raw = zeros(dx,dy,dz,dt-1);
        Z_raw = zeros(dx,dy,dz,dt-1); 
        Z_pld = zeros(dx,dy,dz,dt-1);
        
        for x = 1:dx
            for y = 1:dy
                for z = 1:dz
                    if mask(x,y,z)>0&&img_S0(x,y,z)>0
                        Zspec = squeeze(img(x,y,z,2:end)./img_S0(x,y,z));
                        Zspec_smooth = smooth(Zspec);
                        zfit.start(3) = (mean(offsets(Zspec_smooth==min(Zspec_smooth(:)))));
                        zfit.lb(3) = (mean(offsets(Zspec_smooth==min(Zspec_smooth(:))))-2);
                        zfit.ub(3) = (mean(offsets(Zspec_smooth==min(Zspec_smooth(:))))+2);
                        o = offsets;
                        o(o<mean(offsets(Zspec_smooth==(min(Zspec_smooth(:)))))-0.75) = [];
                        o(o>mean(offsets(Zspec_smooth==(min(Zspec_smooth(:)))))+0.75) = [];
                        freq.fit = o;
                        zfit.start(1) = 1-min(Zspec_smooth(:));
                        if isnan(zfit.ub)
                            n
                        elseif isnan(zfit.lb)
                            n
                        end

                        [Zspec_final,freq,ss,rsq]=qCEST_fitlib_Zfit(freq, Zspec, zfit,interp_opts,acq);
                        WASSR_fit(x,y,z,:) = Zspec_final.Zspec_fit;
                        WASSR_raw(x,y,z,:) = Zspec_final.Zspec;
                        B0_img(x,y,z) = ss(3);
                        rsq_img(x,y,z) = rsq;
                        Z_raw(x,y,z,:) = Zspec;
                        Z_pld(x,y,z,:) = (Zspec-(1-ss(1)))/(ss(1));
                    end
                end
            end
            waitbar(x/dx,h,['Fitting dB0 ',num2str(round(x/dx*100)),'% completed...']);
            drawnow;
        end
    elseif ndims(mask)==2
        img_S0 = squeeze(img(:,:,1));
        [dx,dy,dt] = size(img);
        
        B0_img = zeros(dx,dy);   
        rsq_img = zeros(dx,dy);
        WASSR_fit = zeros(dx,dy,dt-1);
        WASSR_raw = zeros(dx,dy,dt-1);
        Z_raw = zeros(dx,dy,dt-1); 
        Z_pld = zeros(dx,dy,dt-1);

        

        for x = 1:dx
            for y = 1:dy
                if mask(x,y)>0
                    Zspec = squeeze(img(x,y,2:end)./img_S0(x,y)); 
                    zfit.start(1) = 1-min(Zspec(:));
                    [Zspec_final,freq,ss,rsq]=qCEST_fitlib_Zfit(freq, Zspec, zfit,interp_opts,acq);
                    WASSR_fit(x,y,:) = Zspec_final.Zspec_fit;
                    WASSR_raw(x,y,:) = Zspec_final.Zspec;
                    B0_img(x,y) = ss(3);                
                    rsq_img(x,y) = rsq;
                    Z_raw(x,y,:) = Zspec;
                    Z_pld(x,y,:) = (Zspec-(1-ss(1)))./ss(1);
                    
                end
            end
            waitbar(x/dx,h,['Fitting dB0 ',num2str(round(x/dx*100)),'% completed...']);
            drawnow;
        end
    end
    close(h)
    aedes_write_nifti(B0_img,strcat(j_output_path,'3b_zWASSR_B0.nii'));
    aedes_write_nifti(WASSR_fit,strcat(j_output_path,'3b_zWASSRf.nii'));
    aedes_write_nifti(WASSR_raw,strcat(j_output_path,'3b_zWASSRx.nii'));
    aedes_write_nifti(rsq_img,strcat(j_output_path,'3b_zWASSR_rsq.nii'));
    
    aedes_write_nifti(Z_raw,strcat(j_output_path,'3c_Zapp_norm.nii'));
    aedes_write_nifti(Z_pld,strcat(j_output_path,'3c_Zapp_pldcorr.nii'));
    
    Z.data.CEST.(hdr_names{j}).Zapp_norm = Z_raw;
    Z.data.CEST.(hdr_names{j}).Zapp_pldc = Z_pld;
    Z.data.B.(hdr_names{j}).B0 = B0_img;

    if isfield(Z.data.B, 'B0')&&B1>Z.data.B.B0.B1
        B0_img = Z.data.B.B0.map;
    else
        if isfield(Z.data.masks,'orig')
            mask = Z.data.masks.orig;
        end
        mask(abs(B0_img)>2) = 0;
        Z.data.masks.orig = Z.data.masks.all;
        Z.data.masks.all = mask;
        Z.data.B.B0.map = B0_img;
        Z.data.B.B0.B1 = B1;
    end

    
    % target_offsets = offsets;
    % target_offsets(target_offsets<min(offsets)+1.9999) = [];
    % target_offsets(target_offsets>max(offsets)-1.9999) = [];
    % target_offsets_new = [target_offsets min(offsets)+2 max(offsets)-2];
    target_offsets_new = linspace(-7,7,281);
    Z_B0c = qCEST_util_B0correction(Z_pld,offsets,B0_img,unique(target_offsets_new),mask);
    
    Z.data.CEST.(hdr_names{j}).Zapp_B0c = Z_B0c;
    aedes_write_nifti(Z_B0c,strcat(j_output_path,'3d_Zapp_B0corr.nii'));
    Z.hdr.CEST.(hdr_names{j}).offsets_c_ppm = unique(target_offsets_new);

end




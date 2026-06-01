function Z = qCEST_qfcn_AREXfit_v2(Z,output_path)

hdr_names = fieldnames(Z.data.CEST);

for j = 1:length(hdr_names)
    if length(hdr_names)==1
        j_output_path = output_path;
    else
        j_output_path = [output_path,'/',hdr_names{j},'/'];
    end

    acq.B1_uT = Z.hdr.CEST.(hdr_names{j}).B1_uT;
    acq.B0_T = Z.hdr.acq.(hdr_names{j}).B0_T;
    offsets.freq = Z.hdr.CEST.(hdr_names{j}).offsets_c_ppm;
    offsets.fit = offsets.freq;
    thresh = [1 sqrt(30)*acq.B1_uT/acq.B0_T];
    offsets.fit(offsets.fit>max([-5.0,min(offsets.fit)+0.5])&offsets.fit<-max(thresh)) = [];
    offsets.fit(offsets.fit<min([5.0,max(offsets.fit)-0.5])&offsets.fit>max(thresh)) = [];
    offsets.fit(abs(offsets.fit)>6) = [];
    interp_opts.csaps_smooth = 1;
    interp_opts.interp_pnts = 1;
    fit_model = 'Model_based';
    start = qCEST_initfit_startpts(1,-2.3,fit_model);
    bnds.lb = zeros(size(start));bnds.lb(1) = -0.01;bnds.lb(6) = -2.5;
    bnds.ub = zeros(size(start));bnds.ub(1) = 0.01;bnds.ub(6) = -2.2;
    zfit = qCEST_util_bounds(start,acq,0.1,fit_model,bnds);
    
    if isfield(Z.data.CEST.(hdr_names{j}),'Zquass_B1c')
        Zquass = Z.data.CEST.(hdr_names{j}).Zquass_B1c;
    else
        Zquass = Z.data.CEST.(hdr_names{j}).Zquass;
    end
    img_T1 = Z.data.T.T1_s;
    mask = Z.data.masks.all;
    h = waitbar(0,'Zback Fitting...');
    
    if ndims(mask)==2
        [dx,dy,dt] = size(Zquass);
        Zlab = zeros(dx,dy,dt);
        MTRRex = zeros(dx,dy,dt);
        AREX = zeros(dx,dy,dt);
        ss_lab = zeros(dx,dy,length(start));
    
        for x = 1:dx
            for y = 1:dy
                if mask(x,y)>0
                    acq.T1 = img_T1(x,y);
                    [Zspec_final,offsets,ss,rsq]=qCEST_fitlib_Zfit(offsets, squeeze(Zquass(x,y,:)), zfit,interp_opts,acq);
                    Zlab(x,y,:) = Zspec_final.Zspec_fit;
                    MTRRex(x,y,:) = Zspec_final.Zspec.^(-1)-Zspec_final.Zspec_fit.^(-1);
                    AREX(x,y,:) = (qCEST_util_vec(squeeze(Zquass(x,y,:))).^(-1)-Zspec_final.Zspec_fit.^(-1))./acq.T1;
                    ss_lab(x,y,:) = ss;
                end
            end
            waitbar(x/dx,h,['Zlab Fitting ',num2str(round(x/dx*100)),'% completed...']);
            drawnow;
        end
    elseif ndims(mask)==3
        [dx,dy,dz,dt] = size(Zquass);
        Zlab = zeros(dx,dy,dz,dt);
        MTRRex = zeros(dx,dy,dz,dt);
        AREX = zeros(dx,dy,dz,dt);
        ss_lab = zeros(dx,dy,dz,length(start));
    
        for x = 1:dx
            for y = 1:dy
                for z = 1:dz
                    if mask(x,y,z)>0&&img_T1(x,y,z)>0
                        % [x,y,z]
                        acq.T1 = img_T1(x,y,z);
                        [Zspec_final,offsets,ss,rsq]=qCEST_fitlib_Zfit(offsets, squeeze(Zquass(x,y,z,:)), zfit,interp_opts,acq);
                        Zlab(x,y,z,:) = Zspec_final.Zspec_fit;
                        MTRRex(x,y,z,:) = Zspec_final.Zspec.^(-1)-Zspec_final.Zspec_fit.^(-1);
                        AREX(x,y,z,:) = (Zspec_final.Zspec.^(-1)-Zspec_final.Zspec_fit.^(-1))./acq.T1;
                        ss_lab(x,y,z,:) = ss;
                    end
                end
            end
            waitbar(x/dx,h,['Zlab Fitting ',num2str(round(x/dx*100)),'% completed...']);
            drawnow;
        end
    end
    % AREX(AREX>2) = NaN;
    close(h);
    Z.data.qCEST.(hdr_names{j}).Zback = Zlab;
    Z.data.qCEST.(hdr_names{j}).MTRRex = MTRRex;
    Z.data.qCEST.(hdr_names{j}).AREX = AREX;
    Z.data.qCEST.(hdr_names{j}).ssback = ss_lab;
    aedes_write_nifti(Zlab,strcat(j_output_path,'6_Zback.nii'));
    aedes_write_nifti(MTRRex,strcat(j_output_path,'6_MTRRex.nii'));
    aedes_write_nifti(AREX,strcat(j_output_path,'6_AREX.nii'));
end

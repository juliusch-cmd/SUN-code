function Z = qCEST_qfcn_AREXfit_v4noB1c(Z,output_path)

hdr_names = fieldnames(Z.data.CEST);
dj = length(hdr_names);
h = waitbar(0,'Zback Fitting...');
% p = gcp('nocreate');
% if isempty(p)
%     parpool(56, 'IdleTimeout', Inf);
% else
%     % p.NumWorkers = 4;
%     p.IdleTimeout = Inf;
% end
for j = 1:dj
    if dj==1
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
    
    % if isfield(Z.data.CEST.(hdr_names{j}),'Zquass_B1c')&&B1c==1
    %     Zquass = Z.data.CEST.(hdr_names{j}).Zquass_B1c;
    % else
    %     Zquass = Z.data.CEST.(hdr_names{j}).Zquass;
    % end
    Zquass = Z.data.CEST.(hdr_names{j}).Zquass;
    img_T1 = Z.data.T.T1_s;
    mask = Z.data.masks.all;
    
    
    if ndims(mask)==2
        [dx,dy,dt] = size(Zquass);
        Zlab = zeros(dx,dy,dt);
        MTRRex = zeros(dx,dy,dt);
        AREX = zeros(dx,dy,dt);
        ss_lab = zeros(dx,dy,length(start));      

        parfor x = 1:dx
            for y = 1:dy
                if mask(x,y)>0
                    Zpx(x).acq.T1 = img_T1(x,y);
                    [Zspec_final,offsets_f,ss,rsq]=qCEST_fitlib_Zfit(offsets, squeeze(Zquass(x,y,:)), zfit,interp_opts,Zpx(x).acq);
                    Zlab(x,y,:) = Zspec_final.Zspec_fit;
                    MTRRex(x,y,:) = Zspec_final.Zspec.^(-1)-Zspec_final.Zspec_fit.^(-1);
                    AREX(x,y,:) = (qCEST_util_vec(squeeze(Zquass(x,y,:))).^(-1)-Zspec_final.Zspec_fit.^(-1))./Zpx(x).acq.T1;
                    ss_lab(x,y,:) = ss;
                end
            end
            
        end
    elseif ndims(mask)==3
        [dx,dy,dz,dt] = size(Zquass);
        Zlab = zeros(dx,dy,dz,dt);
        MTRRex = zeros(dx,dy,dz,dt);
        AREX = zeros(dx,dy,dz,dt);
        ss_lab = zeros(dx,dy,dz,length(start));

        [acq.T1,T1_std] = qCEST_util_MeanOutImg(img_T1,mask);
        [Z_mean,Z_std] = qCEST_util_MeanOutImg(Zquass,mask);
        [Zspec_final,offsets,ss,rsq]=qCEST_fitlib_Zfit(offsets, Z_mean, zfit,interp_opts,acq);
        acq.T1img = img_T1;fit_model = 'Model_based';zfit.start;
        [paramss]=qCEST_qfcn_IDEAL(Zquass,mask,offsets,ss,acq,interp_opts,fit_model,bnds);
        
        parfor x = 1:dx
            for y = 1:dy
                for z = 1:dz
                    if mask(x,y,z)>0&&img_T1(x,y,z)>0
                        % [x,y,z]
                        Zpx_temp = [];
                        Zpx_temp.zfit = zfit;
                        Zpx_temp.zfit.start = squeeze(paramss(x,y,1,z,:));
                        Zpx_temp.acq = acq;
                        Zpx_temp.acq.T1 = img_T1(x,y,z);
                        Zpx_temp.offsets = offsets;
                        [Zspec_final,Zpx_temp.offsets,ss,rsq]=qCEST_fitlib_Zfit(Zpx_temp.offsets, squeeze(Zquass(x,y,z,:)), Zpx_temp.zfit,interp_opts,Zpx_temp.acq);
                        Zpx_temp.acqp(1) = 1/Zpx_temp.acq.T1;
                        Zpx_temp.acqp(2) = Zpx_temp.zfit.start(2);
                        Zpx_temp.acqp(3) = acq.B0_T;
                        Zpx_temp.acqp(4) = acq.B1_uT;
                        Zpx_temp.acqp(5) = Zpx_temp.zfit.start(3);
                        Zspec_final.Zspec_fit0 = qCEST_fcn_eqR(Zpx_temp.zfit.start(4:end),Zpx_temp.offsets.freq,Zpx_temp.acqp)+Zpx_temp.zfit.start(1).*ones(size(Zpx_temp.offsets.freq));
                        Zlab(x,y,z,:) = Zspec_final.Zspec_fit0;
                        MTRRex(x,y,z,:) = Zspec_final.Zspec.^(-1)-Zspec_final.Zspec_fit0.^(-1);
                        AREX(x,y,z,:) = (Zspec_final.Zspec.^(-1)-Zspec_final.Zspec_fit0.^(-1))./Zpx_temp.acq.T1;
                        ss_lab(x,y,z,:) = ss;
                    end
                end
            end
            
        end
    end
    % AREX(AREX>2) = NaN;
    % if isfield(Z.data.CEST.(hdr_names{j}),'Zquass_B1c')&&B1c==1
    %     Z.data.qCEST.(hdr_names{j}).Zback0 = Zlab;
    %     Z.data.qCEST.(hdr_names{j}).MTRRex0 = MTRRex;
    %     Z.data.qCEST.(hdr_names{j}).AREX0 = AREX;
    %     Z.data.qCEST.(hdr_names{j}).ssback = ss_lab;
    %     aedes_write_nifti(Zlab,strcat(j_output_path,'6_Zback0.nii'));
    %     aedes_write_nifti(MTRRex,strcat(j_output_path,'6_MTRRex0.nii'));
    %     aedes_write_nifti(AREX,strcat(j_output_path,'6_AREX0.nii'));       
    % else
        Z.data.qCEST.(hdr_names{j}).Zback = Zlab;
        Z.data.qCEST.(hdr_names{j}).MTRRex = MTRRex;
        Z.data.qCEST.(hdr_names{j}).AREX = AREX;
        Z.data.qCEST.(hdr_names{j}).ssback_noC = ss_lab;
        aedes_write_nifti(Zlab,strcat(j_output_path,'6_Zback.nii'));
        aedes_write_nifti(MTRRex,strcat(j_output_path,'6_MTRRex.nii'));
        aedes_write_nifti(AREX,strcat(j_output_path,'6_AREX.nii'));
    % end
    waitbar(j/dj,h,['Zback Fitting ',num2str(round(j/dj*100)),'% completed...']);
    drawnow;
end
close(h);
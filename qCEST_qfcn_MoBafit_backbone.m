function Z = qCEST_qfcn_MoBafit_backbone(Z,fit,output_path)
%% fit = {MT,delta,fix_offset}
fit_model = 'Model_based';
Z.hdr.fit = fit;
Z.hdr.fit.fit_model = fit_model;
% p = gcp('nocreate');
% if isempty(p)
%     parpool(4, 'IdleTimeout', Inf);
% else
%     % p.NumWorkers = 4;
%     p.IdleTimeout = Inf;
% end
    
interp_opts.csaps_smooth = 1;
interp_opts.interp_pnts = 1;
Z.hdr.fit.interp_opts = interp_opts;

start_base = qCEST_initfit_startpts(fit.MT,fit.delta,fit_model);



bnds_base.lb = zeros(size(start_base));bnds_base.lb(1) = -0.01;
bnds_base.ub = zeros(size(start_base));bnds_base.ub(1) = 0.01;
if fit.fix_offset==1
    bnds_base.lb(6:3:end) = start_base(6:3:end)-0.15*(1-fit.bb);
    bnds_base.ub(6:3:end) = start_base(6:3:end)+0.15*(1-fit.bb);
end

o_peaks = [];
for n = 1:length(fit.delta)
    if fit.bb(n)~=1
        o_peaks(length(o_peaks)+1:length(o_peaks)+151,1) = linspace(fit.delta(n)-0.15,fit.delta(n)+0.15,151);
    end
end

hdr_names = fieldnames(Z.data.CEST);



for j = 1:length(hdr_names)
    if length(hdr_names)==1
        j_output_path = output_path;
    else
        j_output_path = [output_path,'/',hdr_names{j},'/'];
    end
    
    acq.B1_uT = Z.hdr.CEST.(hdr_names{j}).B1_uT;
    acq.B0_T = Z.hdr.acq.(hdr_names{j}).B0_T;
    acq.T1 = 1;

    start_base_j = start_base;
    start_base_j(8:3:end) = start_base(8:3:end)*(9.4/acq.B0_T);

    if isfield(Z.data.CEST.(hdr_names{j}),'Zquass_B1c')
        img_data = Z.data.CEST.(hdr_names{j}).Zquass_B1c;
    else
        img_data = Z.data.CEST.(hdr_names{j}).Zquass;
    end
    mask = Z.data.masks.brain;
    offsets.freq = Z.hdr.CEST.(hdr_names{j}).offsets_c_ppm;
    % offsets.fit = offsets.freq;
    
    [spectra_mean,spectra_std] = qCEST_util_MeanOutImg(img_data,mask);
    [ssback_mean,ssback_std] = qCEST_util_MeanOutImg(Z.data.qCEST.(hdr_names{j}).ssback,mask);
    % bnds_peaks = bnds_base;
    % bnds_peaks.lb(5:3:end) = ~fit.bb*0.2;
    % bnds_peaks.ub(5:3:end) = ~fit.bb*0.2;
    % 
    % bnds_peaks.lb(7:3:end) = bnds_peaks.lb(7:3:end).*~fit.bb(2:end);
    % bnds_peaks.ub(7:3:end) = bnds_peaks.ub(7:3:end).*~fit.bb(2:end);
    % start_peaks = start_base;
    % start_peaks(5:3:end) = start_base(5:3:end).*fit.bb + ~fit.bb*0.2;
    % start_peaks(7:3:end) = start_base(7:3:end).*~fit.bb(2:end);
    % start_peaks(1:length(ssback_mean)) = ssback_mean;
    % bnds_peaks.lb(1:length(ssback_mean)) = ssback_mean;
    % bnds_peaks.ub(1:length(ssback_mean)) = ssback_mean;
    % bnds_peaks.lb(4) = 0;
    % offsets_peaks = offsets; offsets_peaks.fit = sort(o_peaks);
    % [Zspec_final,offsets_peaks,ss_peaks,rsq,flag]=qCEST_qfcn_iterate(spectra_mean,start_peaks,offsets_peaks,acq,interp_opts,fit_model,bnds_peaks);
    % h_fig = figure;hold on
    % plot(offsets_peaks.target,Zspec_final.Zcurves_fine(:,2:end))
    ss_peaks = qCEST_fcn_ReqR(spectra_mean,offsets.freq,ssback_mean,fit.delta,acq);
    ss_peaks(1) = [];
    sw_peaks = qCEST_fcn_ReqR(spectra_mean,offsets.freq,[ssback_mean(1:3) zeros(size(ssback_mean(1:3)))],fit.delta,acq);
    sw_peaks(1) = [];
    start = start_base_j;
    bnds = bnds_base;

    bnds.ub(5:6) = ssback_mean(5:6);bnds.lb(5:6) = ssback_mean(5:6);
    bnds.ub(4) = ssback_mean(4);bnds.lb(4) = ssback_mean(4);
    bnds.lb([8,11]) = 1;


    start(7:3:end) = ss_peaks;
    start(1:length(ssback_mean)) = ssback_mean;
    bnds.ub(7:3:end) = sw_peaks.*~fit.bb(2:end);
    % bnds.lb(7:3:end) = 0.95*ss_peaks(7:3:end).*~fit.bb(2:end);
    % bnds.lb(9:3:end) = fit.delta(2:end).*~fit.bb(2:end);
    % bnds.ub(9:3:end) = fit.d.*~fit.bb(2:end);
    % start(9:3:end) = start_base(9:3:end).*~fit.bb(2:end);
    % o_weighted = unique([offsets.freq o_peaks.']);
    % offsets.fit = sort(o_weighted);
    % [Zspec_final,offsets,ss,rsq,flag]=qCEST_qfcn_iterate(spectra_mean,start,offsets,acq,interp_opts,fit_model,bnds);
    % bnds.ub(7:end) = 0;
    % bnds.lb(7:end) = 0;
    % bnds.lb(7:3:end) = 0.3*ss_peaks(7:3:end).*~fit.bb(2:end);
    offsets.fit = offsets.freq;
    [Zspec_final,offsets,ss,rsq,flag]=qCEST_qfcn_iterate(spectra_mean,start,offsets,acq,interp_opts,fit_model,bnds);
    h_fig = figure;
    set(gca,'ColorOrderIndex',1)
    plot(offsets.target,Zspec_final.Zcurves_fine(:,2:end));
    if ndims(mask)==2
        img_data_3D(:,:,1,:) = img_data;
        img_data_3D(:,:,2,:) = img_data;
        img_data_3D(:,:,3,:) = img_data;
        mask_3D(:,:,1) = mask;
        mask_3D(:,:,2) = mask;
        mask_3D(:,:,3) = mask;
        [paramss]=qCEST_qfcn_IDEAL_ssback(img_data_3D,mask_3D,offsets,ss,acq,interp_opts,fit_model,bnds_base,Z.data.qCEST.(hdr_names{j}).ssback);
        paramss = squeeze(paramss(:,:,1,1,:));
    elseif ndims(mask)==3
        img_data_3D = img_data;
        mask_3D = mask;
        % j
        [paramss]=qCEST_qfcn_IDEAL_ssback(img_data_3D,mask_3D,offsets,ss,acq,interp_opts,fit_model,bnds_base,Z.data.qCEST.(hdr_names{j}).ssback);
        paramss = squeeze(paramss);
    end
    close(h_fig)
    Z.data.qCEST.(hdr_names{j}).MoBaSS = paramss;
    aedes_write_nifti(paramss,strcat(j_output_path,'5_MoBaSS.nii'));
    
end


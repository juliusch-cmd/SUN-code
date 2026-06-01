function Z = qCEST_qfcn_MoBafitv6(Z,fit,output_path,B1c)
%% fit = {MT,delta,fix_offset}
%% tiered fitting
fit_model = 'Model_based';

interp_opts.csaps_smooth = 1;
interp_opts.interp_pnts = 1;
Z.hdr.fit = fit;
Z.hdr.fit.fit_model = fit_model;
Z.hdr.fit.interp_opts = interp_opts;

start_base = qCEST_initfit_startpts(fit.MT,fit.delta,fit_model);
bnds_base.lb = zeros(size(start_base));bnds_base.lb(1) = -0.01;
bnds_base.ub = zeros(size(start_base));bnds_base.ub(1) = 0.01;
if fit.fix_offset==1
    bnds_base.lb(6:3:end) = start_base(6:3:end)-0.15*(1-Z.hdr.fit.bb);
    bnds_base.ub(6:3:end) = start_base(6:3:end)+0.15*(1-Z.hdr.fit.bb);
end

hdr_names = fieldnames(Z.data.CEST);
% hdr_names = {'Z2b_0p75'};

o_peaks = [];
o_bb = Z.hdr.CEST.(hdr_names{1}).offsets_c_ppm;
start_bb = start_base;
bnds_bb = bnds_base;
peak_idx = zeros(size(start_base));
peak_amp_idx = zeros(size(start_base));

for n = 1:length(fit.delta)
    if fit.bb(n)~=1&&fit.speak(n)~=0
        o_peaks(length(o_peaks)+1:length(o_peaks)+151,1) = linspace(fit.delta(n)-0.15,fit.delta(n)+0.15,151);
        o_bb((o_bb>fit.delta(n)-0.3)&(o_bb<fit.delta(n)+0.3)) = [];
        peak_idx(3*(n)+1:3*(n+1)) = [1 1 1];
        peak_amp_idx(3*(n)+1:3*(n+1)) = [1 0 0];
        peak_width_idx(3*(n)+1:3*(n+1)) = [0 1 0];
    end
end

start_bb(peak_idx==1) = [];
bnds_bb.lb(peak_idx==1) = [];
bnds_bb.ub(peak_idx==1) = [];

for j = 1:length(hdr_names)    
    Z_temp.acq.B1_uT = Z.hdr.CEST.(hdr_names{j}).B1_uT;
    Z_temp.acq.B1_uT = Z.hdr.CEST.(hdr_names{j}).B1_uT;
    Z_temp.acq.B0_T = Z.hdr.acq.(hdr_names{j}).B0_T;
    Z_temp.acq.T1 = 1;
    if isfield(Z.data.CEST.(hdr_names{j}),'Zquass_B1c')&&B1c==1
        Z_temp.data.CEST.Zquass_B1c = Z.data.CEST.(hdr_names{j}).Zquass_B1c;
    end
    Z_temp.data.CEST.Zquass = Z.data.CEST.(hdr_names{j}).Zquass;
    Z_temp.data.masks.all = Z.data.masks.all;
    Z_temp.offsets.freq = Z.hdr.CEST.(hdr_names{j}).offsets_c_ppm;
    Z_temp.offsets.fit = Z_temp.offsets.freq;
    Z_temp.data.qCEST = Z.data.qCEST.(hdr_names{j});
    Zpx(j) = Z_temp;
end
 


for j = 1:length(hdr_names)   
    if length(hdr_names)==1
        j_output_path = output_path;
    else
        j_output_path = [output_path,'/',hdr_names{j},'/'];
    end
    acq = Zpx(j).acq;
    if isfield(Z.data.CEST.(hdr_names{j}),'Zquass_B1c')&&B1c==1
        img_data = Zpx(j).data.CEST.Zquass_B1c;
    else
        img_data = Zpx(j).data.CEST.Zquass;
    end
    mask = Zpx(j).data.masks.all;
    offsets = Zpx(j).offsets;
    fitj = fit;
    o_bbj = o_bb;
    o_bbj((o_bbj>max(offsets.freq))) = [];
    o_bbj((o_bbj<min(offsets.freq))) = [];
    offsets_bbj.freq = o_bbj;
    offsets_bbj.fit = o_bbj;
    
    [spectra_mean,spectra_std] = qCEST_util_MeanOutImg(img_data,mask);
    if isfield(Z.data.CEST.(hdr_names{j}),'Zquass_B1c')&&B1c==1
        [ssback_mean,ssback_std] = qCEST_util_MeanOutImg(Zpx(j).data.qCEST.ssback,mask);
    else
        [ssback_mean,ssback_std] = qCEST_util_MeanOutImg(Zpx(j).data.qCEST.ssback_noC,mask);
    end

    spectra_bb = interp1(offsets.freq,spectra_mean,o_bbj);
    

    start_bb(10) = 0.0005;
    bnds_bb.ub(10) = 0.0005;
    [Zspec_final_bb,offsets_bb,ss_bb,rsq_bb,flag]=qCEST_qfcn_iterate(spectra_bb,start_bb,offsets_bbj,acq,interp_opts,fit_model,bnds_bb);
    offsets_peaks = offsets; offsets_peaks.fit = sort(o_peaks);

    ss_peaks = qCEST_fcn_ReqR(spectra_mean,offsets.freq,ss_bb,fitj.delta((fitj.bb==0)&(fitj.speak~=0)),acq);
    sw_peaks = qCEST_fcn_ReqR(spectra_mean,offsets.freq,[ssback_mean(1:3) zeros(1,length(ss_bb)-3)],fitj.delta((fitj.bb==0)&(fitj.speak~=0)),acq);

    start = start_base;
    bnds = bnds_base;
    start(peak_amp_idx==1) = ss_peaks;
    start(peak_idx==0) = ss_bb;
    bnds.ub(peak_amp_idx==1) = sw_peaks;
    bnds.lb(peak_width_idx==1) = 0.2;
    bnds.ub(peak_width_idx==1) = 4;
    % bnds.lb(7:3:end) = 0.95*ss_peaks(7:3:end).*~fit.bb(2:end);
    % bnds.lb(9:3:end) = ss_peaks(9:3:end).*~fit.bb(2:end);
    % bnds.ub(9:3:end) = ss_peaks(9:3:end).*~fit.bb(2:end);
    % start(9:3:end) = ss_peaks(9:3:end).*~fit.bb(2:end);
    o_weighted = unique([offsets.freq o_peaks.']);
    offsets.fit = sort(o_weighted);
    % [Zspec_final,offsets,ss,rsq,flag]=qCEST_qfcn_iterate(spectra_mean,start,offsets,acq,interp_opts,fit_model,bnds);
    % bnds.ub(7:end) = 0;
    % bnds.lb(7:end) = 0;
    % bnds.lb(7:3:end) = 0.3*ss_peaks(7:3:end).*~fit.bb(2:end);
    start_bb(10) = 0.0005;
    bnds_bb.ub(10) = 0.0005;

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
        bnds_base.ub(19) = 0.0005;
        ss(19) = 0;
        bnds_base.lb(6) = -4;
        bnds_base.ub(6) = 0;
        [paramss]=qCEST_qfcn_IDEALv2(img_data_3D,mask_3D,offsets,ss,acq,interp_opts,fit_model,bnds_base);
        paramss = squeeze(paramss(:,:,1,1,:));
    elseif ndims(mask)==3
        img_data_3D = img_data;
        mask_3D = mask;
        bnds_base.ub(19) = 0.0005;
        ss(19) = 0;
        bnds_base.lb(6) = -4;
        bnds_base.ub(6) = 0;
        [paramss]=qCEST_qfcn_IDEALv2(img_data_3D,mask_3D,offsets,ss,acq,interp_opts,fit_model,bnds_base);
        paramss = squeeze(paramss);
    end
    close(h_fig)
    Zout(j).data.qCEST.MoBaSS = paramss;
    aedes_write_nifti(paramss,strcat(j_output_path,'5_MoBaSS.nii'));
    
end

for j = 1:length(hdr_names)
    if B1c==1
        Z.data.qCEST.(hdr_names{j}).MoBaSS_B1c = Zout(j).data.qCEST.MoBaSS;
    else
        Z.data.qCEST.(hdr_names{j}).MoBaSS = Zout(j).data.qCEST.MoBaSS;
    end
end




function Z = qCEST_qfcn_MoBafitv3(Z,fit,output_path)
%% fit = {MT,delta,fix_offset}
fit_model = 'Model_based';

% p = gcp('nocreate');
% if isempty(p)
%     parpool(56, 'IdleTimeout', Inf);
% else
%     % p.NumWorkers = 4;
%     p.IdleTimeout = Inf;
% end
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

o_peaks = [];
for n = 1:length(fit.delta)-1
    if fit.bb(n)~=1
        o_peaks(length(o_peaks)+1:length(o_peaks)+151,1) = linspace(fit.delta(n)-0.15,fit.delta(n)+0.15,151);
    end
end

hdr_names = fieldnames(Z.data.CEST);



for j = 1:length(hdr_names)    
    Z_temp.acq.B1_uT = Z.hdr.CEST.(hdr_names{j}).B1_uT;
    Z_temp.acq.B1_uT = Z.hdr.CEST.(hdr_names{j}).B1_uT;
    Z_temp.acq.B0_T = Z.hdr.acq.(hdr_names{j}).B0_T;
    Z_temp.acq.T1 = 1;
    if isfield(Z.data.CEST.(hdr_names{j}),'Zquass_B1c')
        Z_temp.data.CEST.Zquass_B1c = Z.data.CEST.(hdr_names{j}).Zquass_B1c;
    else
        Z_temp.data.CEST.Zquass_B1c = Z.data.CEST.(hdr_names{j}).Zquass;
    end
    Z_temp.data.masks.all = Z.data.masks.all;
    % Z_temp.data.masks.brain = Z.data.masks.brain;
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
    G_ppm = qCEST_util_FWHM(1000,acq.B1_uT,acq.B0_T);
    img_data = Zpx(j).data.CEST.Zquass_B1c;
    mask = Zpx(j).data.masks.all;
    offsets = Zpx(j).offsets;
    
    [spectra_mean,spectra_std] = qCEST_util_MeanOutImg(img_data,mask);
    [ssback_mean,ssback_std] = qCEST_util_MeanOutImg(Zpx(j).data.qCEST.ssback,mask);
    % bnds_peaks = bnds_base;
    % bnds_peaks.lb(5:3:end) = ~fit.bb*0.1;
    % bnds_peaks.ub(5:3:end) = ~fit.bb*0.1;
    % start_peaks(7:3:end) = start_base(7:3:end).*~fit.bb(2:end);
    % bnds_peaks.lb(7:3:end) = bnds_peaks.lb(7:3:end).*~fit.bb(2:end);
    % bnds_peaks.ub(7:3:end) = bnds_peaks.ub(7:3:end).*~fit.bb(2:end);
    % start_peaks = start_base;
    % start_peaks(5:3:end) = start_base(5:3:end).*fit.bb + ~fit.bb*0.1;
    % start_peaks(1:length(ssback_mean)) = ssback_mean;
    
    % bnds_peaks.ub(1:length(ssback_mean)) = ssback_mean;
    offsets_peaks = offsets; offsets_peaks.fit = sort(o_peaks);
    % [Zspec_final,offsets_peaks,ss_peaks,rsq,flag]=qCEST_qfcn_iterate(spectra_mean,start_peaks,offsets_peaks,acq,interp_opts,fit_model,bnds_peaks);
    % h_fig = figure;hold on
    % plot(offsets_peaks.target,Zspec_final.Zcurves_fine(:,2:end))
    ss_peaks = qCEST_fcn_ReqR(spectra_mean,offsets.freq,ssback_mean,fit.delta,acq);
    sw_peaks = qCEST_fcn_ReqR(spectra_mean,offsets.freq,[ssback_mean(1:3) zeros(size(ssback_mean(1:3)))],fit.delta,acq);
    start = start_base;
    bnds = bnds_base;
    start(4:3:end) = ss_peaks.*~fit.bb+start_base(4:3:end).*fit.bb;
    start(1:length(ssback_mean)) = ssback_mean;
    bnds.ub(4:3:end) = sw_peaks.*~fit.bb+bnds_base.ub(4:3:end).*fit.bb;
    bnds.ub(5:3:end) = G_ppm*fit.speak+bnds.ub(5:3:end).*~fit.speak;

    bnds.lb(1:length(ssback_mean)-1) = 0.8*ssback_mean(1:length(ssback_mean)-1) ;
    
    o_weighted = unique([offsets.freq o_peaks.']);
    offsets.fit = sort(o_weighted);
    
    if ~all(fit.delta~=-2.5)
        start(find(fit.delta ==-2.5)*3+1) = 0;
        bnds.ub(find(fit.delta ==-2.5)*3+1) = 0;
    end
    if ~all(fit.delta~=-1.6)
        start(find(fit.delta ==-1.6)*3+1) = 0;
        bnds.ub(find(fit.delta ==-1.6)*3+1) = 0;
    end

    [Zspec_final,offsets,ss,rsq,flag]=qCEST_qfcn_iterate(spectra_mean,start,offsets,acq,interp_opts,fit_model,bnds);
    h_fig = figure;
    set(gca,'ColorOrderIndex',1)
    plot(offsets.target,Zspec_final.Zcurves_fine(:,2:end));

    mask = Zpx(j).data.masks.all;

    if ndims(mask)==2
        img_data_3D(:,:,1,:) = img_data;
        img_data_3D(:,:,2,:) = img_data;
        img_data_3D(:,:,3,:) = img_data;
        mask_3D(:,:,1) = mask;
        mask_3D(:,:,2) = mask;
        mask_3D(:,:,3) = mask;
        [paramss]=qCEST_qfcn_IDEAL(img_data_3D,mask_3D,offsets,ss,acq,interp_opts,fit_model,bnds_base);
        paramss = squeeze(paramss(:,:,1,1,:));
    elseif ndims(mask)==3
        img_data_3D = img_data;
        mask_3D = mask;
        [paramss]=qCEST_qfcn_IDEAL(img_data_3D,mask_3D,offsets,ss,acq,interp_opts,fit_model,bnds_base);
        paramss = squeeze(paramss);
    end
    close(h_fig)
    Zout(j).data.qCEST.MoBaSS = paramss;
    aedes_write_nifti(paramss,strcat(j_output_path,'5_MoBaSS.nii'));
    
end

for j = 1:length(hdr_names)
    Z.data.qCEST.(hdr_names{j}).MoBaSS = Zout(j).data.qCEST.MoBaSS;
end




function Z = qCEST_qfcn_MoBafitnB1c(Z,fit,output_path)
%% fit = {MT,delta,fix_offset}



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

o_peaks = [];
for n = 1:length(fit.delta)-1
    if fit.bb(n)~=1
        o_peaks(length(o_peaks)+1:length(o_peaks)+151,1) = linspace(fit.delta(n)-0.15,fit.delta(n)+0.15,151);
    end
end

hdr_names = fieldnames(Z.data.CEST);



for j = 1:length(hdr_names)    
    Z_temp.acq.B1_pct = Z.data.B.B1_pct;
    Z_temp.acq.B1_uT = Z.hdr.CEST.(hdr_names{j}).B1_uT;
    Z_temp.acq.B0_T = Z.hdr.acq.(hdr_names{j}).B0_T;
    Z_temp.acq.T1 = 1;
    % Z_temp.data.CEST.Zquass_B1c = Z.data.CEST.(hdr_names{j}).Zquass_B1c;
    Z_temp.data.CEST.Zquass = Z.data.CEST.(hdr_names{j}).Zquass;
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
    
    img_data = Zpx(j).data.CEST.Zquass;
    mask = Zpx(j).data.masks.all;
    offsets = Zpx(j).offsets;
    ssback_img = Zpx(j).data.qCEST.ssback_noC;
    
    [spectra_mean,spectra_std] = qCEST_util_MeanOutImg(img_data,mask);
    [ssback_mean,ssback_std] = qCEST_util_MeanOutImg(Zpx(j).data.qCEST.ssback_noC,mask);
    [dB1_mean,dB1_std] = qCEST_util_MeanOutImg(acq.B1_pct,mask);
    G_ppm = qCEST_util_FWHM(1000,acq.B1_uT*dB1_mean/100,acq.B0_T);
    % bnds_peaks = bnds_base;
    % bnds_peaks.lb(5:3:end) = ~fit.bb*0.1;
    % bnds_peaks.ub(5:3:end) = ~fit.bb*0.1;
    % start_peaks(7:3:end) = start_base(7:3:end).*~fit.bb(2:end);
    % bnds_peaks.lb(7:3:end) = bnds_peaks.lb(7:3:end).*~fit.bb(2:end);
    % bnds_peaks.ub(7:3:end) = bnds_peaks.ub(7:3:end).*~fit.bb(2:end);
    % start_peaks = start_base;
    % start_peaks(5:3:end) = start_base(5:3:end).*fit.bb + ~fit.bb*0.1;
    % start_peaks(1:length(ssback_mean)) = ssback_mean;
    % bnds_peaks.lb(1:length(ssback_mean)) = ssback_mean;
    % bnds_peaks.ub(1:length(ssback_mean)) = ssback_mean;
    offsets_peaks = offsets; offsets_peaks.fit = sort(o_peaks);
    % [Zspec_final,offsets_peaks,ss_peaks,rsq,flag]=qCEST_qfcn_iterate(spectra_mean,start_peaks,offsets_peaks,acq,interp_opts,fit_model,bnds_peaks);
    % h_fig = figure;hold on
    % plot(offsets_peaks.target,Zspec_final.Zcurves_fine(:,2:end))
    ss_peaks = qCEST_fcn_ReqR(spectra_mean,offsets.freq,ssback_mean,fit.delta(2:end-1),acq);
    sw_peaks = qCEST_fcn_ReqR(spectra_mean,offsets.freq,[ssback_mean(1:3) zeros(size(ssback_mean(1:3)))],fit.delta(2:end-1),acq);
    start = start_base;
    bnds = bnds_base;
    start(7:3:4+3*length(fit.delta(2:end-1))) = ss_peaks;
    start(1:length(ssback_mean)) = ssback_mean;
    bnds.ub(7:3:4+3*length(fit.delta(2:end-1))) = sw_peaks.*~fit.bb(2:end-1);
    bnds.ub(5:3:end) = G_ppm*fit.speak+bnds.ub(5:3:end).*~fit.speak;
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
        % [paramss]=qCEST_qfcn_IDEAL(img_data_3D,mask_3D,offsets,ss,acq,interp_opts,fit_model,bnds_base);
        paramss = vxl_by_vxl(img_data_3D,mask_3D,offsets,ss,acq,interp_opts,fit_model,bnds,fit,ssback_img);
    end
    close(h_fig)
    Zout(j).data.qCEST.MoBaSSnB1c = paramss;
    aedes_write_nifti(paramss,strcat(j_output_path,'5_MoBaSSnB1c.nii'));
    clear img_data_3D mask_3D paramss
    
end

for j = 1:length(hdr_names)
    Z.data.qCEST.(hdr_names{j}).MoBaSSnB1c = Zout(j).data.qCEST.MoBaSSnB1c;
end

end

function paramss = vxl_by_vxl(img,mask,offsets,start,acq,interp_opts,fit_model,bnds,fit,ssback_img)
p = gcp('nocreate');
if isempty(p)
    parpool(56, 'IdleTimeout', Inf);
else
    % p.NumWorkers = 4;
    p.IdleTimeout = Inf;
end

[dx,dy,dz,dt] = size(img);
paramss = zeros(dx,dy,dz,length(start));
G_ppm = qCEST_util_FWHM(1000,acq.B1_uT,acq.B0_T);

parfor x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if mask(x,y,z)~=0&&sum(squeeze(img(x,y,z,:)))~=0
                % if [x,y,z] == [24,14,1]
                    % [x,y,z]
                % end
                bnds1 = bnds;
                start1 = start;
                acq1 = acq;
                acq1.B1_uT = acq.B1_uT*acq.B1_pct(x,y,z)/100;
                G_ppm_vx = qCEST_util_FWHM(1000,acq1.B1_uT,acq1.B0_T);                
                bnds1.ub(5:3:end) = G_ppm_vx*fit.speak/G_ppm+bnds1.ub(5:3:end).*~fit.speak;
                ss_peaks1 = qCEST_fcn_ReqR(squeeze(img(x,y,z,:)),offsets.freq,squeeze(ssback_img(x,y,z,:)),fit.delta(2:end-1),acq1);
                sw_peaks1 = qCEST_fcn_ReqR(squeeze(img(x,y,z,:)),offsets.freq,[squeeze(ssback_img(x,y,z,1:3)).' zeros(1,3)],fit.delta(2:end-1),acq1);
                start1(7:3:4+3*length(fit.delta(2:end-1))) = ss_peaks1;
                start1(1:size(ssback_img,4)) = ssback_img(x,y,z,:);
                bnds1.ub(7:3:4+3*length(fit.delta(2:end-1))) = sw_peaks1.*~fit.bb(2:end-1);                
                [Zspec_final,offsets_final,ss,rsq]=qCEST_qfcn_iterate_no(squeeze(img(x,y,z,:)),start1,offsets,acq1,interp_opts,fit_model,bnds1);
                paramss(x,y,z,:) = ss;
            end
        end
    end
end

end



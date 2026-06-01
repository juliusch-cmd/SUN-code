function Z = qCEST_qfcn_mapgenerate_v2(Z,base_path,output_dir)

    output_path = [base_path,output_dir,'/process/'];    
    hdr_names = fieldnames(Z.data.CEST);
    [dx,dy,dz] = size(Z.data.masks.all);   
    APT_map_Zquass= zeros(dx,dy,dz,length(hdr_names));
    APTst_map_Zquass = zeros(dx,dy,dz,length(hdr_names));
    % dMRAPTR_Zquass= zeros(dx,dy,dz,length(hdr_names));
    pHenH_map_Zquass = zeros(dx,dy,dz,length(hdr_names));
    
    
    
    for n = 1:length(hdr_names)
        APT_lab = 3.6; APT_ref = -3.6;
        [Z.data.qCEST.(hdr_names{n}).APT_map.Zquass,Z.data.qCEST.(hdr_names{n}).APT_inv.Zquass] = qCEST_util_Zdiff(Z.data.CEST.(hdr_names{n}).Zquass,Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm,APT_lab,APT_ref,Z.data.masks.all);
        APT_map_Zquass(:,:,:,n) = Z.data.qCEST.(hdr_names{n}).APT_map.Zquass;
        
        % [Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.L.mean,Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.L.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).APT_map.Zquass,Z.data.masks.lesion);
        % [Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.C.mean,Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.C.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).APT_map.Zquass,Z.data.masks.contra);
        % Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.contrast.mean = Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.C.mean-Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.L.mean;
        % Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.contrast.std = (Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.C.std.^2+Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.L.std.^2).^.5;
        % Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.contrast.CVR = Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.contrast.mean./Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.contrast.std;
        % 
        pHenH_lab = 2; pHenH_ref = 3.6;
        [Z.data.qCEST.(hdr_names{n}).pHenH_map.Zquass,Z.data.qCEST.(hdr_names{n}).pHenH_inv.Zquass] = qCEST_util_Zdiff(Z.data.CEST.(hdr_names{n}).Zquass,Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm,pHenH_lab,pHenH_ref,Z.data.masks.all);
        pHenH_map_Zquass(:,:,:,n) = Z.data.qCEST.(hdr_names{n}).pHenH_map.Zquass;
        
        APTst_lab = 3.6; APTst_ref = [3 4.2];
        [Z.data.qCEST.(hdr_names{n}).APTst_map.Zquass,Z.data.qCEST.(hdr_names{n}).APTst_inv.Zquass] = qCEST_util_Zdiff(Z.data.CEST.(hdr_names{n}).Zquass,Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm,APTst_lab,APTst_ref,Z.data.masks.all);
        APTst_map_Zquass(:,:,:,n) = Z.data.qCEST.(hdr_names{n}).APTst_map.Zquass;
        
        % [Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.L.mean,Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.L.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).APTst_map.Zquass,Z.data.masks.lesion);
        % [Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.C.mean,Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.C.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).APTst_map.Zquass,Z.data.masks.contra);
        % Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.contrast.mean = Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.C.mean-Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.L.mean;
        % Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.contrast.std = (Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.C.std.^2+Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.L.std.^2).^.5;
        % Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.contrast.CVR = Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.contrast.mean./Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.contrast.std;
        % 
        % MMTR_ref = [-3.6 3.6]; MMTR_lab = [];
        % [Z.data.qCEST.(hdr_names{n}).MMTR.Zquass,MMTR_zero3] = qCEST_util_Zdiff(Z.data.CEST.(hdr_names{n}).Zquass,Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm,MMTR_lab,MMTR_ref,Z.data.masks.brain);
        % clear MMTR_zero1 MMTR_zero2 MMTR_zero3        
        % trend_img = [];
        % trend_img(:,:,:,1) = Z.data.T.T1_s;trend_img(:,:,:,2) = Z.data.qCEST.(hdr_names{n}).MMTR.Zquass;
        % [Z.data.qCEST.(hdr_names{n}).dMRAPTR.Zquass,Z.data.qCEST.(hdr_names{n}).MRAPTR.Zquass,Z.data.qCEST.(hdr_names{n}).MRAPT_b.Zquass] = qCEST_util_Ziso(Z.data.qCEST.(hdr_names{n}).APT_map.Zquass,trend_img,Z.data.masks.left,Z.data.masks.brain);
        % dMRAPTR_Zquass(:,:,:,n) = Z.data.qCEST.(hdr_names{n}).dMRAPTR.Zquass;
        % 
        % [Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.L.mean,Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.L.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).dMRAPTR.Zquass,Z.data.masks.lesion);
        % [Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.C.mean,Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.C.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).dMRAPTR.Zquass,Z.data.masks.contra);
        % Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.contrast.mean = Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.C.mean-Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.L.mean;
        % Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.contrast.std = (Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.C.std.^2+Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.L.std.^2).^.5;
        % Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.contrast.CVR = Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.contrast.mean./Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.contrast.std;
        % 
        % [Z.MCAO.qCEST.(hdr_names{n}).Zspectra.Zquass.L.mean,Z.MCAO.qCEST.(hdr_names{n}).Zspectra.Zquass.L.std] = qCEST_util_MeanImg(Z.data.CEST.(hdr_names{n}).Zquass,Z.data.masks.lesion);
        % [Z.MCAO.qCEST.(hdr_names{n}).Zspectra.Zquass.C.mean,Z.MCAO.qCEST.(hdr_names{n}).Zspectra.Zquass.C.std] = qCEST_util_MeanImg(Z.data.CEST.(hdr_names{n}).Zquass,Z.data.masks.contra);
        % 
        % [Z.MCAO.qCEST.(hdr_names{n}).Zback.L.mean,Z.MCAO.qCEST.(hdr_names{n}).Zback.L.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).Zback,Z.data.masks.lesion);
        % [Z.MCAO.qCEST.(hdr_names{n}).Zback.C.mean,Z.MCAO.qCEST.(hdr_names{n}).Zback.C.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).Zback,Z.data.masks.contra);
        % [Z.MCAO.qCEST.(hdr_names{n}).AREX.L.mean,Z.MCAO.qCEST.(hdr_names{n}).AREX.L.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).AREX,Z.data.masks.lesion);
        % [Z.MCAO.qCEST.(hdr_names{n}).AREX.C.mean,Z.MCAO.qCEST.(hdr_names{n}).AREX.C.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).AREX,Z.data.masks.contra);
    end

    aedes_write_nifti(APT_map_Zquass,[output_path,'APT_map_quass.nii']);
    aedes_write_nifti(APTst_map_Zquass,[output_path,'APTst_map_quass.nii']);
    aedes_write_nifti(pHenH_map_Zquass,[output_path,'pHenH_map_quass.nii']);
    % aedes_write_nifti(dMRAPTR_Zquass,[output_path,'dMRAPTR_quass.nii']);


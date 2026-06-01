function Z = qCEST_qfcn_mapgenerate_MCAO(Z,base_path,output_dir)

    output_path = [base_path,output_dir,'/process/'];
    if ~isdir(output_path)
        mkdir(output_path)
    end
    hdr_names = fieldnames(Z.data.CEST);
    [dx,dy,dz] = size(Z.data.masks.all);   
    APT_map_Zquass= zeros(dx,dy,dz,length(hdr_names));
    APTst_map_Zquass = zeros(dx,dy,dz,length(hdr_names));
    dMRAPTR_Zquass= zeros(dx,dy,dz,length(hdr_names));
    pH_map_Zquass= zeros(dx,dy,dz,length(hdr_names));
    
    
    for n = 1:length(hdr_names)
        pH_lab = 2; pH_ref = 3.6;
        [Z.data.qCEST.(hdr_names{n}).pH_map.Zquass,Z.data.qCEST.(hdr_names{n}).pH_inv.Zquass] = qCEST_util_Zdiff(Z.data.CEST.(hdr_names{n}).Zquass,Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm,pH_lab,pH_ref,Z.data.masks.brain);
        pH_map_Zquass(:,:,:,n) = Z.data.qCEST.(hdr_names{n}).pH_map.Zquass;
        
        [Z.MCAO.qCEST.(hdr_names{n}).pH_map.Zquass.L.mean,Z.MCAO.qCEST.(hdr_names{n}).pH_map.Zquass.L.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).pH_map.Zquass,Z.data.masks.lesion);
        [Z.MCAO.qCEST.(hdr_names{n}).pH_map.Zquass.C.mean,Z.MCAO.qCEST.(hdr_names{n}).pH_map.Zquass.C.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).pH_map.Zquass,Z.data.masks.contra);
        Z.MCAO.qCEST.(hdr_names{n}).pH_map.Zquass.contrast.mean = Z.MCAO.qCEST.(hdr_names{n}).pH_map.Zquass.C.mean-Z.MCAO.qCEST.(hdr_names{n}).pH_map.Zquass.L.mean;
        Z.MCAO.qCEST.(hdr_names{n}).pH_map.Zquass.contrast.std = (Z.MCAO.qCEST.(hdr_names{n}).pH_map.Zquass.C.std.^2+Z.MCAO.qCEST.(hdr_names{n}).pH_map.Zquass.L.std.^2).^.5;
        Z.MCAO.qCEST.(hdr_names{n}).pH_map.Zquass.contrast.CVR = Z.MCAO.qCEST.(hdr_names{n}).pH_map.Zquass.contrast.mean./Z.MCAO.qCEST.(hdr_names{n}).pH_map.Zquass.contrast.std;
        

        APT_lab = 3.6; APT_ref = -3.6;
        [Z.data.qCEST.(hdr_names{n}).APT_map.Zquass,Z.data.qCEST.(hdr_names{n}).APT_inv.Zquass] = qCEST_util_Zdiff(Z.data.CEST.(hdr_names{n}).Zquass,Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm,APT_lab,APT_ref,Z.data.masks.brain);
        APT_map_Zquass(:,:,:,n) = Z.data.qCEST.(hdr_names{n}).APT_map.Zquass;
        
        [Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.L.mean,Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.L.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).APT_map.Zquass,Z.data.masks.lesion);
        [Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.C.mean,Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.C.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).APT_map.Zquass,Z.data.masks.contra);
        Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.contrast.mean = Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.C.mean-Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.L.mean;
        Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.contrast.std = (Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.C.std.^2+Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.L.std.^2).^.5;
        Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.contrast.CVR = Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.contrast.mean./Z.MCAO.qCEST.(hdr_names{n}).APT_map.Zquass.contrast.std;
        
        APTst_lab = 3.6; APTst_ref = [3 4.2];
        [Z.data.qCEST.(hdr_names{n}).APTst_map.Zquass,Z.data.qCEST.(hdr_names{n}).APTst_inv.Zquass] = qCEST_util_Zdiff(Z.data.CEST.(hdr_names{n}).Zquass,Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm,APTst_lab,APTst_ref,Z.data.masks.brain);
        APTst_map_Zquass(:,:,:,n) = Z.data.qCEST.(hdr_names{n}).APTst_map.Zquass;
        
        [Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.L.mean,Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.L.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).APTst_map.Zquass,Z.data.masks.lesion);
        [Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.C.mean,Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.C.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).APTst_map.Zquass,Z.data.masks.contra);
        Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.contrast.mean = Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.C.mean-Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.L.mean;
        Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.contrast.std = (Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.C.std.^2+Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.L.std.^2).^.5;
        Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.contrast.CVR = Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.contrast.mean./Z.MCAO.qCEST.(hdr_names{n}).APTst_map.Zquass.contrast.std;
        
        MMTR_ref = [-3.6 3.6]; MMTR_lab = [];
        [Z.data.qCEST.(hdr_names{n}).MMTR.Zquass,MMTR_zero3] = qCEST_util_Zdiff(Z.data.CEST.(hdr_names{n}).Zquass,Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm,MMTR_lab,MMTR_ref,Z.data.masks.brain);
        clear MMTR_zero1 MMTR_zero2 MMTR_zero3        
        trend_img = [];
        trend_img(:,:,:,1) = Z.data.T.T1_s;trend_img(:,:,:,2) = Z.data.qCEST.(hdr_names{n}).MMTR.Zquass;
        ROI_left = Z.data.masks.left.*Z.data.masks.lesion;ROI_right = Z.data.masks.right.*Z.data.masks.lesion;
        if sum(ROI_left(:))>sum(ROI_right(:))
            ROIc = Z.data.masks.right;
        else
            ROIc = Z.data.masks.left;
        end
        [Z.data.qCEST.(hdr_names{n}).dMRAPTR.Zquass,Z.data.qCEST.(hdr_names{n}).MRAPTR.Zquass,Z.data.qCEST.(hdr_names{n}).MRAPT_b.Zquass] = qCEST_util_Ziso(Z.data.qCEST.(hdr_names{n}).APT_map.Zquass,trend_img,ROIc,Z.data.masks.brain);
        clear ROI_left ROI_right ROIc
        dMRAPTR_Zquass(:,:,:,n) = Z.data.qCEST.(hdr_names{n}).dMRAPTR.Zquass;
        
        [Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.L.mean,Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.L.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).dMRAPTR.Zquass,Z.data.masks.lesion);
        [Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.C.mean,Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.C.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).dMRAPTR.Zquass,Z.data.masks.contra);
        Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.contrast.mean = Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.C.mean-Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.L.mean;
        Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.contrast.std = (Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.C.std.^2+Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.L.std.^2).^.5;
        Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.contrast.CVR = Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.contrast.mean./Z.MCAO.qCEST.(hdr_names{n}).dMRAPTR.Zquass.contrast.std;
    
        [Z.MCAO.qCEST.(hdr_names{n}).Zspectra.Zquass.L.mean,Z.MCAO.qCEST.(hdr_names{n}).Zspectra.Zquass.L.std] = qCEST_util_MeanImg(Z.data.CEST.(hdr_names{n}).Zquass,Z.data.masks.lesion);
        [Z.MCAO.qCEST.(hdr_names{n}).Zspectra.Zquass.C.mean,Z.MCAO.qCEST.(hdr_names{n}).Zspectra.Zquass.C.std] = qCEST_util_MeanImg(Z.data.CEST.(hdr_names{n}).Zquass,Z.data.masks.contra);
        
        if isfield(Z.data.qCEST.(hdr_names{n}),'Zback')
            [Z.MCAO.qCEST.(hdr_names{n}).Zback.L.mean,Z.MCAO.qCEST.(hdr_names{n}).Zback.L.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).Zback,Z.data.masks.lesion);
            [Z.MCAO.qCEST.(hdr_names{n}).Zback.C.mean,Z.MCAO.qCEST.(hdr_names{n}).Zback.C.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).Zback,Z.data.masks.contra);
        end
        if isfield(Z.data.qCEST.(hdr_names{n}),'AREX')
            [Z.MCAO.qCEST.(hdr_names{n}).AREX.L.mean,Z.MCAO.qCEST.(hdr_names{n}).AREX.L.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).AREX,Z.data.masks.lesion);
            [Z.MCAO.qCEST.(hdr_names{n}).AREX.C.mean,Z.MCAO.qCEST.(hdr_names{n}).AREX.C.std] = qCEST_util_MeanImg(Z.data.qCEST.(hdr_names{n}).AREX,Z.data.masks.contra);
        end
    end

    aedes_write_nifti(APT_map_Zquass,[output_path,'APT_map_quass.nii']);
    aedes_write_nifti(APTst_map_Zquass,[output_path,'APTst_map_quass.nii']);
    aedes_write_nifti(dMRAPTR_Zquass,[output_path,'dMRAPTR_quass.nii']);

    aedes_write_nifti(pH_map_Zquass,[output_path,'pH_map_quass.nii']);


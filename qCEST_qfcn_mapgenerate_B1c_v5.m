function Z = qCEST_qfcn_mapgenerate_B1c_v5(Z,base_path,output_dir,B1c)
    
    output_path = [base_path,output_dir,'/process/'];
    if ~isfolder(output_path)
        mkdir(output_path);
    end 
    hdr_names = fieldnames(Z.data.CEST);
    [dx,dy,dz] = size(Z.data.masks.all);   
    APT_map_Zquass_B1c= zeros(dx,dy,dz,length(hdr_names));
    APTst_map_Zquass_B1c = zeros(dx,dy,dz,length(hdr_names));
    pH_map_Zquass_B1c= zeros(dx,dy,dz,length(hdr_names));
    APT_map_Zquass= zeros(dx,dy,dz,length(hdr_names));
    APTst_map_Zquass = zeros(dx,dy,dz,length(hdr_names));
    pH_map_Zquass= zeros(dx,dy,dz,length(hdr_names));
    
    
    for n = 1:length(hdr_names)
        if B1c==1
            pH_lab = 2; pH_ref = 3.6;
            [Z.data.qCEST.(hdr_names{n}).pH_map.Zquass_B1c,Z.data.qCEST.(hdr_names{n}).pH_inv.Zquass_B1c] = qCEST_util_Zdiff(Z.data.CEST.(hdr_names{n}).Zquass_B1c,Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm,pH_lab,pH_ref,Z.data.masks.all);
            pH_map_Zquass_B1c(:,:,:,n) = Z.data.qCEST.(hdr_names{n}).pH_map.Zquass_B1c;
            
            APT_lab = 3.6; APT_ref = -3.6;
            [Z.data.qCEST.(hdr_names{n}).APT_map.Zquass_B1c,Z.data.qCEST.(hdr_names{n}).APT_inv.Zquass_B1c] = qCEST_util_Zdiff(Z.data.CEST.(hdr_names{n}).Zquass_B1c,Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm,APT_lab,APT_ref,Z.data.masks.all);
            APT_map_Zquass_B1c(:,:,:,n) = Z.data.qCEST.(hdr_names{n}).APT_map.Zquass_B1c;
            
            APTst_lab = 3.6; APTst_ref = [3 4.2];
            [Z.data.qCEST.(hdr_names{n}).APTst_map.Zquass_B1c,Z.data.qCEST.(hdr_names{n}).APTst_inv.Zquass_B1c] = qCEST_util_Zdiff(Z.data.CEST.(hdr_names{n}).Zquass_B1c,Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm,APTst_lab,APTst_ref,Z.data.masks.all);
            APTst_map_Zquass_B1c(:,:,:,n) = Z.data.qCEST.(hdr_names{n}).APTst_map.Zquass_B1c;
        else
            pH_lab = 2; pH_ref = 3.6;
            [Z.data.qCEST.(hdr_names{n}).pH_map.Zquass,Z.data.qCEST.(hdr_names{n}).pH_inv.Zquass] = qCEST_util_Zdiff(Z.data.CEST.(hdr_names{n}).Zquass,Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm,pH_lab,pH_ref,Z.data.masks.all);
            pH_map_Zquass(:,:,:,n) = Z.data.qCEST.(hdr_names{n}).pH_map.Zquass;
            
            APT_lab = 3.6; APT_ref = -3.6;
            [Z.data.qCEST.(hdr_names{n}).APT_map.Zquass,Z.data.qCEST.(hdr_names{n}).APT_inv.Zquass] = qCEST_util_Zdiff(Z.data.CEST.(hdr_names{n}).Zquass,Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm,APT_lab,APT_ref,Z.data.masks.all);
            APT_map_Zquass(:,:,:,n) = Z.data.qCEST.(hdr_names{n}).APT_map.Zquass;
            
            APTst_lab = 3.6; APTst_ref = [3 4.2];
            [Z.data.qCEST.(hdr_names{n}).APTst_map.Zquass,Z.data.qCEST.(hdr_names{n}).APTst_inv.Zquass] = qCEST_util_Zdiff(Z.data.CEST.(hdr_names{n}).Zquass,Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm,APTst_lab,APTst_ref,Z.data.masks.all);
            APTst_map_Zquass(:,:,:,n) = Z.data.qCEST.(hdr_names{n}).APTst_map.Zquass; 
        end        
    end

    if B1c==1
        aedes_write_nifti(APT_map_Zquass_B1c,[output_path,'APT_map_quass_B1c.nii']);
        aedes_write_nifti(APTst_map_Zquass_B1c,[output_path,'APTst_map_quass_B1c.nii']);
        aedes_write_nifti(pH_map_Zquass_B1c,[output_path,'pH_map_quass_B1c.nii']);
    else
        aedes_write_nifti(APT_map_Zquass,[output_path,'APT_map_quass.nii']);
        aedes_write_nifti(APTst_map_Zquass,[output_path,'APTst_map_quass.nii']);
        aedes_write_nifti(pH_map_Zquass,[output_path,'pH_map_quass.nii']);
    end



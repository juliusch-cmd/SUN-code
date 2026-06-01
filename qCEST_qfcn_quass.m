function Z = qCEST_qfcn_quass(Z,output_path)

hdr_names = fieldnames(Z.data.CEST);
dj = length(hdr_names);
h = waitbar(0,'QUASS reconstruction...');
p = gcp('nocreate');
if isempty(p)
    parpool(56, 'IdleTimeout', Inf);
else
    % p.NumWorkers = 4;
    p.IdleTimeout = Inf;
end
for j = 1:dj
    if dj==1
        j_output_path = output_path;
    else
        j_output_path = [output_path,'/',hdr_names{j},'/'];
    end

    CEST_hdr = Z.hdr.CEST.(hdr_names{j});
    CEST_hdr.B1_uT = Z.hdr.CEST.(hdr_names{j}).B1_uT;
    CEST_hdr.offsets_ppm = Z.hdr.CEST.(hdr_names{j}).offsets_c_ppm;
    CEST_hdr.Tsat1 = Z.hdr.CEST.(hdr_names{j}).Tsat_s(1);
    acq_hdr = Z.hdr.acq.(hdr_names{j});
    acq_hdr.B0_T = Z.hdr.acq.(hdr_names{j}).B0_T;
    acq_hdr.slc_order = Z.hdr.acq.(hdr_names{j}).slc_order+1;
    acq_hdr.Trec = Z.hdr.acq.(hdr_names{j}).Trec;
    acq_hdr.Pld = 0;
    acq_hdr.N_slices = Z.hdr.acq.(hdr_names{j}).N_slices;
    
    if length(Z.hdr.CEST.(hdr_names{j}).Tsat_s)>1
        CEST_hdr.Tsat2 = Z.hdr.CEST.(hdr_names{j}).Tsat_s(2);
    else
        CEST_hdr.Tsat2 = 0;
    end
    if length(Z.hdr.acq.(hdr_names{j}).N_slices)==1
        acq_hdr.NA = 1;
    else
        acq_hdr.NA = Z.hdr.acq.(hdr_names{j}).NA;
    end
    
    img_Z = Z.data.CEST.(hdr_names{j}).Zapp_B0c;
    img_T1 = Z.data.T.T1_s;
    mask = Z.data.masks.all;
    mask(img_T1==0) = 0;
    if isfield(Z.data.B,'B1_pct')
        CEST_B1pct = Z.data.B.B1_pct;
    else
        CEST_B1pct = 100*ones(size(mask));
    end



    
    
    if ndims(mask)==2
        [dx,dy,dt] = size(img_Z);
        Zquass = zeros(dx,dy,dt);
        parfor x = 1:dx
            for y = 1:dy
                if mask(x,y)*img_T1(x,y)*all(~isnan(img_Z(x,y,:)))*CEST_B1pct(x,y)~=0
                    Zpx(x).Relaxation.T1 = img_T1(x,y);
                    Zquass(x,y,:) = qCEST_util_quass(squeeze(img_Z(x,y,:)),CEST_hdr,acq_hdr,Zpx(x).Relaxation,1);
                end
            end
            % waitbar(x/dx,h,['QUASS reconstruction ',num2str(round(x/dx*100)),'% completed...']);
            % drawnow;
        end
    elseif ndims(mask)==3
        [dx,dy,dz,dt] = size(img_Z);
        Zquass = zeros(dx,dy,dz,dt);
        parfor x = 1:dx
            for y = 1:dy
                for z = 1:dz
                    if mask(x,y,z)*img_T1(x,y,z)*all(~isnan(img_Z(x,y,z,:)))*CEST_B1pct(x,y,z)~=0
                        Zpx_temp = [];
                        Zpx_temp.Relaxation.T1 = img_T1(x,y,z);
                        CEST_hdr_q = CEST_hdr;
                        CEST_hdr_q.B1_uT = CEST_hdr.B1_uT.*CEST_B1pct(x,y,z)/100;                       
                       % [x,y,z]
                        % if [x y z]==[31 33 7]
                        %     hdr_names{j}
                        %     [x,y,z]
                        % end
                        spec = squeeze(img_Z(x,y,z,:));spec(spec<0) = 0;
                        Zquass(x,y,z,:) = qCEST_util_quass(spec,CEST_hdr_q,acq_hdr,Zpx_temp.Relaxation,z);                    
                    end
                end
            end
            
        end
    end
    
    
    Z.data.CEST.(hdr_names{j}).Zquass = Zquass;
    aedes_write_nifti(Zquass,strcat(j_output_path,'4_Zquass.nii'));
    waitbar(j/dj,h,['QUASS reconstruction ',num2str(round(j/dj*100)),'% completed...']);
    drawnow;
end
close(h)




function Z = qCEST_qfcn_B1correction(Z,output_path)

hdr_names = fieldnames(Z.data.CEST);
[dx,dy,dz,dt] = size(Z.data.CEST.(hdr_names{1}).Zquass);
Z_data = zeros(dx,dy,dz,dt,length(hdr_names));
Z_corrected = zeros(dx,dy,dz,dt,length(hdr_names));
B1_list = zeros(1,length(hdr_names));
B1_data = Z.data.B.B1_pct;
mask = Z.data.masks.all;

for j = 1:length(hdr_names)
    Z_data(:,:,:,:,j) = Z.data.CEST.(hdr_names{j}).Zquass;
    B1_list(j) = Z.hdr.CEST.(hdr_names{j}).B1_uT;
end

h = waitbar(0,'B1 correction...');

for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if mask(x,y,z)>0&&B1_data(x,y,z)>0
                for t = 1:dt
                    Zspec = squeeze(Z_data(x,y,z,t,:)./(ones(size(Z_data(x,y,z,t,:)))-Z_data(x,y,z,t,:)));
                    if length(unique(Zspec))==length(B1_list)&&all(~isnan(Zspec))
                        Zspec2 = interp1((B1_list.*B1_data(x,y,z)./100).^(-2),Zspec,B1_list.^(-2),'linear','extrap');
                        Z_corrected(x,y,z,t,:) = (Zspec2.^(-1)+ones(size(Zspec2))).^(-1);
                    end
                end
            end
        end
    end
    waitbar(x/dx,h,['B1 correction ',num2str(round(x/dx*100)),'% completed...']);
    drawnow;
end

close(h)

for j = 1:length(hdr_names)
    if length(hdr_names)==1
        j_output_path = output_path;
    else
        j_output_path = [output_path,'/',hdr_names{j},'/'];
    end

    Z.data.CEST.(hdr_names{j}).Zquass_B1c = squeeze(Z_corrected(:,:,:,:,j));
    aedes_write_nifti(squeeze(Z_corrected(:,:,:,:,j)),strcat(j_output_path,'5_Zquass_B1c.nii'));
end
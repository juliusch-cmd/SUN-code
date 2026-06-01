function Z = qCEST_qfcn_kexmapAROSE(Z,base_path,output_dir,power_bounds,delta)

output_path = [base_path,output_dir,'/process_15p2T/'];    
hdr_names = fieldnames(Z.data.CEST);
masks = Z.data.masks.all;
[dx,dy,dz] = size(masks);
gamma = 42.57;
R2s = 100;

for n = 1:length(hdr_names)
    [power_names,matches] = strsplit(hdr_names{n},'\s*_\s*','DelimiterType','RegularExpression');
    [powers,matches] = strsplit(power_names{2},'\s*p\s*','DelimiterType','RegularExpression');
    B1_list(n) = str2double(powers{1})+str2double(powers{2})/100;
end

hdr_names(((B1_list<power_bounds(1))+(B1_list>power_bounds(2)))==1) = [];
B1_list(((B1_list<power_bounds(1))+(B1_list>power_bounds(2)))==1) = [];

AREX = zeros(dx,dy,dz,length(B1_list));

for n = 1:length(B1_list)
    offsets = Z.hdr.CEST.(hdr_names{n}).offsets_c_ppm;
    [M,I] = min(abs(offsets-delta));
    A_slice = Z.data.qCEST.(hdr_names{n}).AREX0(:,:,:,I(1));
    masks(isnan(A_slice)) = 0;
    masks(~isfinite(A_slice)) = 0;
    masks(A_slice<=0) = 0;
    A_slice(isnan(A_slice)) = 0;
    A_slice(~isfinite(A_slice)) = 0;
    A_slice(A_slice<=0) = 0;   
    AREX(:,:,:,n) = A_slice;
end

kex_map = zeros(dx,dy,dz);
f_map = zeros(dx,dy,dz);
b_map = zeros(dx,dy,dz,2);

for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if (masks(x,y,z)~=0)&&all(AREX(x,y,z,:))
                Aspec = squeeze(AREX(x,y,z,:));
                [Ys, b_map(x,y,z,1), b_map(x,y,z,2)] = A_LinearFitting(Aspec.^(-1),(B1_list*gamma*2*pi()).^(-2));
                kex_map(x,y,z) = (sqrt(R2s^2+4*abs(b_map(x,y,z,2)/b_map(x,y,z,1)))-R2s)/2;
                f_map(x,y,z) = (kex_map(x,y,z)*b_map(x,y,z,1))^(-1);
            end
        end
    end
end

delta_name = [num2str(floor(delta)),'p',num2str(floor((delta-floor(delta))*10)),num2str(round((delta*10-floor(delta*10))*10))];
Z.data.qCEST.(['Kex_',delta_name,'_0']) = kex_map;
Z.data.qCEST.(['f_',delta_name,'_0']) = f_map;
aedes_write_nifti(kex_map,[output_path,'kex_',delta_name,'_0','.nii']);
aedes_write_nifti(f_map,[output_path,'f_map_',delta_name,'_0','.nii']);

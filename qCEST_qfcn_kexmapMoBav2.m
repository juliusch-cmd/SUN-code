function Z = qCEST_qfcn_kexmapMoBav2(Z,base_path,output_dir,power_bounds,curve_idx,B1c)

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
    if B1c==1
        A_slice = squeeze(Z.data.qCEST.(hdr_names{n}).MoBaSS(:,:,:,curve_idx*3-2));
    else
        A_slice = squeeze(Z.data.qCEST.(hdr_names{n}).MoBaSSnB1c(:,:,:,curve_idx*3-2));
    end    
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
            if (masks(x,y,z)~=0)&&all(AREX(x,y,z,:))&&Z.data.T.T1_s(x,y,z)~=0
                Aspec = squeeze(AREX(x,y,z,:))./Z.data.T.T1_s(x,y,z);
                if B1c ==1
                    X0 = (B1_list*gamma*2*pi()).^(-2);
                else
                    X0 = (B1_list*gamma*2*pi()*Z.data.B.B1_pct(x,y,z)/100).^(-2);
                end
                [Ys, b_map(x,y,z,1), b_map(x,y,z,2)] = A_LinearFitting(Aspec.^(-1),X0);
                kex_map(x,y,z) = (sqrt(R2s^2+4*abs(b_map(x,y,z,2)/b_map(x,y,z,1)))-R2s)/2;
                f_map(x,y,z) = (kex_map(x,y,z)*b_map(x,y,z,1))^(-1);
            end
        end
    end
end

kex_map(~isfinite(kex_map)) = 0;
f_map(~isfinite(f_map)) = 0;
delta_names = {'DWS','ssMT','Amide','Guan','NOE','PCr','NOE_1.6','Amine'};
delta_name = delta_names{curve_idx};
Z.data.qCEST.(['Kex_',delta_name,'_MoBa']) = kex_map;
Z.data.qCEST.(['f_',delta_name,'_MoBa']) = f_map;
aedes_write_nifti(kex_map,[output_path,'kex_',delta_name,'_MoBa','.nii']);
aedes_write_nifti(f_map,[output_path,'f_map_',delta_name,'_MoBa','.nii']);

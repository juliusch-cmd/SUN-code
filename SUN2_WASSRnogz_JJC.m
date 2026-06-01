function B0_img = SUN2_WASSRnogz_JJC(param_path,img_path,filenum,mask)

image = aedes_read_nifti([img_path,'rmc_img',num2str(filenum),'.nii']);
img = squeeze(image.FTDATA);
img = img(end:-1:1,end:-1:1,:,:);
% img = permute(squeeze(image),[2 1 3 4]);

method = readBrukerParamFile([param_path,num2str(filenum),'/method']);
offsets = method.SUN_FreqOffset_List.*method.SUN_InitFreq./method.SUN_FreqOffset_List(1);
% slice_order = method.PVM_ObjOrderList;
img_S0 = squeeze(img(:,:,:,1));
% thr = max(img_S0(:)).*thresh;
[dx,dy,dz,dt] = size(img);

B0_img = zeros(dx,dy,dz);
S0_img = zeros(dx,dy,dz);
rsq_img = zeros(dx,dy,dz);
WASSR_fit = zeros(dx,dy,dz,dt);
WASSR_raw = zeros(dx,dy,dz,dt);
interp_opts.csaps_smooth = 1;interp_opts.interp_pnts = 1;
freq.freq = offsets;
o = offsets;
o(abs(offsets)>0.5) = [];
freq.fit = o;
zfit.start = [1 2 0];zfit.fit_model = 'Lorentzian';zfit.lb = [0.1 0.1 -2];zfit.ub = [1.5 10 2];
acq.T1 = 1;
acq.B0 = method.SUN_FreqOffset_List(1)/method.SUN_InitFreq/42.57;

for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if mask(x,y,z)>0
                Zspec = squeeze(img(x,y,z,1:end)./img_S0(x,y,z));                
                [Zspec_final,freq,ss,rsq]=qCEST_fitlib_Zfit(freq, Zspec, zfit,interp_opts,acq);
                WASSR_fit(x,y,z,:) = Zspec_final.Zspec_fit;
                WASSR_raw(x,y,z,:) = Zspec_final.Zspec;
                B0_img(x,y,z) = ss(3);
                rsq_img(x,y,z) = rsq;
                S0_img(x,y,z) = img_S0(x,y,z);
            end
        end
    end
end

aedes_write_nifti(B0_img,strcat(img_path,'B0_WASSRs.nii'));
aedes_write_nifti(WASSR_fit,strcat(img_path,'fWASSRs.nii'));
aedes_write_nifti(WASSR_raw,strcat(img_path,'xWASSRs.nii'));
aedes_write_nifti(rsq_img,strcat(img_path,'WASSR_rsqs.nii'));
aedes_write_nifti(S0_img,strcat(img_path,'S0s.nii'));


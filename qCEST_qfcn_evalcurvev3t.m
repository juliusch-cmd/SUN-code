function Z = qCEST_qfcn_evalcurvev3t(Z)

img_T1 = Z.data.T.T1_s;
% hdr_names = fieldnames(Z.data.CEST);
hdr_names = {'Z2b_0p75'};
curve_names = {'DWS','ssMT','APT','Guan','NOE_3p5','PCr','Amine'};
dj = length(hdr_names);
% h = waitbar(0,'QUASS reconstruction...');
% p = gcp('nocreate');
% if isempty(p)
%     parpool(56, 'IdleTimeout', Inf);
% else
%     % p.NumWorkers = 4;
%     p.IdleTimeout = Inf;
% end
for j = 1:dj

    freq = Z.hdr.CEST.(hdr_names{j}).offsets_c_ppm;
    MoBaSS = Z.data.qCEST.(hdr_names{j}).MoBaSS_B1c;
    fit_model = Z.hdr.fit.fit_model;
    acq.B1_uT = Z.hdr.CEST.(hdr_names{j}).B1_uT;
    
    [dx,dy,dz,dt] = size(MoBaSS);
    Curve_img = zeros(dx,dy,dz,length(freq),dt/3);
    C_img_T1 = Curve_img;
    MoBaSS_T1 = zeros(size(MoBaSS));
    
    for x = 1:dx
        for y = 1:dy
            for z = 1:dz
                if Z.data.masks.all(x,y,z)~=0&&img_T1(x,y,z)~=0
                    Curve_img(x,y,z,:,:) = qCEST_util_evalcurve(squeeze(MoBaSS(x,y,z,:)),freq,acq,fit_model);
                    C_img_T1(x,y,z,:,:) = qCEST_util_evalcurve(squeeze(MoBaSS(x,y,z,:)),freq,acq,fit_model)/img_T1(x,y,z);
                    MoBaSS_T1(x,y,z,[2 4:3:end]) = MoBaSS(x,y,z,[2 4:3:end])/img_T1(x,y,z);
                end
            end
        end
    end
    Z.data.qCEST.(hdr_names{j}).MoBaSS_T1 = MoBaSS_T1;
    for c = 1:length(curve_names)
        Z.data.qCEST.(hdr_names{j}).(['C_',curve_names{c}]) = squeeze(Curve_img(:,:,:,:,c));
        Z.data.qCEST.(hdr_names{j}).(['Cn_',curve_names{c}]) = squeeze(C_img_T1(:,:,:,:,c));
    end
end
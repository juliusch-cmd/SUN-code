function Z = SUN4_B1calibnii_rev_JJC(param_path,img_path,filenum,Z)

p = gcp('nocreate');
if isempty(p)
    parpool(4, 'IdleTimeout', Inf);
else
    % p.NumWorkers = 4;
    p.IdleTimeout = Inf;
end
image = aedes_read_nifti([img_path,'rMC_',num2str(filenum),'.nii.gz']);
img = squeeze(image.FTDATA);
image = aedes_read_nifti([img_path,'MC_',num2str(filenum),'.nii']);
img_cut = squeeze(image.FTDATA)==0;
if isfield(Z.data.masks,'idx')
    if Z.data.masks.idx==2
        img = img(end:-1:1,end:-1:1,:,:);
        img_cut = img_cut(end:-1:1,end:-1:1,:,:);
    end
end
% img = permute(squeeze(image),[2 1 3 4]);
mask = Z.data.masks.all;

method = readBrukerParamFile([param_path,num2str(filenum),'/method']);
B1_val = method.SUN_B1FlipAngle;

img_S0 = abs(squeeze(img(:,:,:,1)));
% thr = max(img_S0(:)).*thresh;
[dx,dy,dz,dt] = size(img);

B1_img = zeros(dx,dy,dz);
mdl = fittype('b*abs(cos(a.*pi()*x./180))','indep','x');
h = waitbar(0,'Fitting B1...');

parfor y = 1:dy
    B1_trends = zeros(dx,dz);
    for x = dx:-1:1
        for z = 1:dz
            if mask(x,y,z)>0&&sum(img_cut(x,y,z,2:end))<dt-2
                % Z_spec = double(squeeze(img(x,y,z,2:end))./img_S0(x,y,z));
                Z_spec = double(squeeze(img(x,y,z,2:end))); 
                B1_x =B1_val.';
                B1_x(img_cut(x,y,z,2:end)~=0) = [];
                Z_spec(img_cut(x,y,z,2:end)~=0) = [];
                B1_x(Z_spec<.02*max(Z_spec)) = [];
                Z_spec(Z_spec<.02*max(Z_spec)) = [];
                % [x,y,z]
                % if [x,y,z]==[2,31,4]
                %     [x,y,z]
                % end
                if length(B1_x)>1
                    % B1_start = max(.96-.0185*x,0.1);
                    B1_trend = B1_trends(x:dx,z);
                    B1_trend(B1_trend==0) = [];
                    if ~isempty(B1_trend)
                        B_lim = mean(B1_trend);
                    else
                        B_lim = 0;
                    end
                    fittedmdl = fit(B1_x,Z_spec,mdl,'StartPoint', [B_lim+0.1 img_S0(x,y,z)], 'Lower',[B_lim 0],'Upper',[2 1.5*img_S0(x,y,z)]);
                    % if fittedmdl.a == 0
                    %     Z_spec = double(squeeze(img(x,y,z,2:end))./img_S0(x,y,z));
                    %     B1_x = B1_val.';
                    %     fittedmdl = fit(B1_x,Z_spec,mdl,'StartPoint', 1, 'Lower',0,'Upper',2);
                    % end
                    B1_img(x,y,z) = fittedmdl.a;
                    B1_trends(x,z) = fittedmdl.a;
                end
            end
        end
    end
    % waitbar(x/dx,h,['Fitting B1 ',num2str(round(x/dx*100)),'% completed...']);
    % drawnow;
end

close(h);
aedes_write_nifti(B1_img,strcat(img_path,'B1_map.nii'));
[B1_calib,im_std] = imgmean_all_JJC(B1_img,squeeze(mask));

Z.data.B.B1_pct = 100.*B1_img;


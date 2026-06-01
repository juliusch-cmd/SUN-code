function [paramss]=qCEST_qfcn_IDEAL_ssback(img_data,msk,offsets,start,acq,interp_opts,fit_model,bnds,ssback)


CESTZ_disp(:,:,1,:,:) = squeeze(img_data);
mask(:,:,1,:) = msk;

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%  Averaged raw/predicted Z within the brain     %%%%%%
    %%%%%  into one Z with very high SNR for first round %%%%%%
    %%%%%  fitting                                       %%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
CESTZ = squeeze(CESTZ_disp);
[Xphase,Yphase,i,mslice] = size(mask);
mask_orig = mask;
if Xphase>Yphase
    ndiff = Xphase-Yphase;
    msk2 = zeros(Xphase,Xphase,mslice);
    mask2 = zeros(Xphase,Xphase,1,mslice);
    CESTZ2 = zeros(Xphase,Xphase,mslice,size(CESTZ,ndims(CESTZ)));
    CESTZ_disp2 = zeros(Xphase,Xphase,1,mslice,size(CESTZ,ndims(CESTZ)));    
    msk2(:,floor(ndiff/2)+1:floor(ndiff/2)+Yphase,:) = msk;
    mask2(:,floor(ndiff/2)+1:floor(ndiff/2)+Yphase,:,:) = mask;    
    CESTZ2(:,floor(ndiff/2)+1:floor(ndiff/2)+Yphase,:,:) = CESTZ;
    ssback2(:,floor(ndiff/2)+1:floor(ndiff/2)+Yphase,:,:) = ssback;
    CESTZ_disp2(:,floor(ndiff/2)+1:floor(ndiff/2)+Yphase,:,:,:) = CESTZ_disp;
    msk = msk2;
    mask = mask2;    
    CESTZ = CESTZ2;
    CESTZ_disp = CESTZ_disp2;
    ssback = ssback2;
    T1img2 = zeros(Xphase,Xphase,mslice);
    if isfield(acq,'T1img')
        T1img2(:,floor(ndiff/2)+1:floor(ndiff/2)+Yphase,:) = acq.T1img;
        acq.T1img =T1img2;
    end
    Yphase = Xphase;
    clear msk2 mask2 T1img2 CESTZ2 CESTZ_disp2 ssback2
elseif Yphase>Xphase
    ndiff = Yphase-Xphase;
    msk2 = zeros(Yphase,Yphase,mslice);
    mask2 = zeros(Yphase,Yphase,1,mslice);
    CESTZ2 = zeros(Yphase,Yphase,mslice,size(CESTZ,ndims(CESTZ)));
    CESTZ_disp2 = zeros(Yphase,Yphase,1,mslice,size(CESTZ,ndims(CESTZ)));
    T1img2 = zeros(Yphase,Yphase,mslice);
    msk2(floor(ndiff/2)+1:floor(ndiff/2)+Xphase,:,:) = msk;
    mask2(floor(ndiff/2)+1:floor(ndiff/2)+Xphase,:,:,:) = mask;    
    CESTZ2(floor(ndiff/2)+1:floor(ndiff/2)+Xphase,:,:,:) = CESTZ;
    ssback2(floor(ndiff/2)+1:floor(ndiff/2)+Xphase,:,:,:) = ssback;
    CESTZ_disp2(floor(ndiff/2)+1:floor(ndiff/2)+Xphase,:,:,:,:) = CESTZ_disp;
    msk = msk2;
    mask = mask2;    
    CESTZ = CESTZ2;
    CESTZ_disp = CESTZ_disp2;
    ssback = ssback2;
    if isfield(acq,'T1img')
        T1img2(floor(ndiff/2)+1:floor(ndiff/2)+Xphase,:,:) = acq.T1img;
        acq.T1img =T1img2;
    end
    Xphase = Yphase;
    clear msk2 mask2 T1img2 CESTZ2 CESTZ_disp2 ssback2
end

B1_uT = acq.B1_uT;
B0 = acq.B0_T;
csaps_smooth = interp_opts.csaps_smooth;% 1 - default no smoothing applied to Z spec before Lorenzfit
interp_pnts = interp_opts.interp_pnts;% 10 - number of points to interpolate between two adjacent freq offsets in the original Z spec

[spectra_mean,spectra_std] = qCEST_util_MeanOutImg(squeeze(CESTZ_disp(:,:,1,:,:)),squeeze(mask));
CESTZ_all = spectra_mean;
% 
% for i=1:length(offsets.freq)
%     CEST_temp=squeeze(CESTZ_disp(:,:,1,:,i));
%     CEST_temp2=CEST_temp(:);
%     CESTZ_all(i)=mean(CEST_temp2(mask(:)>0));
%     clear CEST_temp CEST_temp2
% end

start = qCEST_util_vec(start);

n_pools = length(start)/3;
if isfield(acq,'T1img')
    [T1_mean,T1_std] = qCEST_util_MeanOutImg(acq.T1img,msk);
    acq.T1 = T1_mean;
end
zfit = qCEST_util_bounds(start,acq,1.5,fit_model,bnds);
[ssback_mean,ssback_std] = qCEST_util_MeanOutImg(ssback,msk);
bnds.lb(4:6) = ssback_mean(4:6);
bnds.ub(4:6) = ssback_mean(4:6);

tic
[Zspec_final0,offsets0,paramss0,rsq0]=qCEST_fitlib_Zfit(offsets, CESTZ_all, zfit,interp_opts,acq);
zfit = qCEST_util_bounds(paramss0,acq,1.5,fit_model,bnds);
[Zspec_final0,offsets0,paramss0,rsq0]=qCEST_fitlib_Z_fit(offsets, CESTZ_all, zfit,interp_opts,acq);
zfit = qCEST_util_bounds(paramss0,acq,1.5,fit_model,bnds);
[Zspec_final0,offsets0,paramss0,rsq0]=qCEST_fitlib_Zfit(offsets, CESTZ_all, zfit,interp_opts,acq);
toc
sprintf('Goodneparamss of fit R^2 is %d',rsq0)

%%%% Check fitting quality of high-SNR global Z-spectrum  %%%%%%%%%%
Z_fig = figure;
subplot (211)
plot(offsets0.freq,Zspec_final0.Zcurves);hold on
% colororder(turbo(n_pools))
plot(offsets0.freq,(1-CESTZ_all),'k.','MarkerSize',15);
plot(offsets0.target,(1-Zspec_final0.Zspec_fine),'k.','MarkerSize',8);
plot(offsets0.target,(1-Zspec_final0.Zspec_finefit),'-k');
plot(offsets0.freq,squeeze(Zspec_final0.Zcurves(:,1)+Zspec_final0.Zcurves(:,2)),'r.','MarkerSize',8);

axis square
xlabel('Frequency Offset [ppm]', 'FontSize',12,'FontName','Trebuchet MS');ylabel('I/I_0', 'FontSize',12,'FontName','Trebuchet MS');
axis([-6 6 0 1]);set(gca,'XDir','reverse');
subplot (212)
plot(offsets0.target,Zspec_final0.Zspec_fine-Zspec_final0.Zspec_finefit,'r');axis square
xlabel('Frequency Offset [ppm]', 'FontSize',12,'FontName','Trebuchet MS');ylabel('Residual', 'FontSize',12,'FontName','Trebuchet MS');
axis([-6 6 -0.02 0.02]);set(gca,'XDir','reverse');

iniMTX=4;
paramss=zeros(iniMTX,iniMTX,1,mslice,size(paramss0,2));
paramssback=zeros(iniMTX,iniMTX,1,mslice,size(ssback_mean,2));
rsq=zeros(Xphase, Yphase,1, mslice);


for i=1:iniMTX
    for j=1:iniMTX
        for k=1:mslice
            paramss(i,j,1,k,:)=paramss0;
            paramssback(i,j,1,k,:) = ssback_mean;
        end
    end
end

tic
for j=0:log2(Xphase/iniMTX)
    for i=1:mslice
        mask_temp(:,:,1,i)=imresize(mask(:,:,1,i),[iniMTX iniMTX]*(2^j),'nearest');
        if isfield(acq,'T1img')
            T1_temp(:,:,1,i) = qCEST_util_imresize_mask(acq.T1img(:,:,i),[iniMTX iniMTX]*(2^j),mask_temp(:,:,1,i));
        end
        for k=1:size(CESTZ,4)
            CESTZ_temp(:,:,i,k)=qCEST_util_imresize_mask(CESTZ(:,:,i,k),[iniMTX iniMTX]*(2^j),mask_temp(:,:,1,i));
            CESTZ_temp(:,:,i,k)=CESTZ_temp(:,:,i,k).*mask_temp(:,:,1,i);
        end
        for l=1:size(paramss0,2)
            %starting points
            ITIstart(:,:,1,i,l)=qCEST_util_imresize_mask(paramss(:,:,1,i,l),[iniMTX iniMTX]*(2^j),mask_temp(:,:,1,i)).*mask_temp(:,:,1,i);           
        end
        for l = 1:size(ssback_mean,2)
            % [j,l]
            ITIback(:,:,1,i,l)=qCEST_util_imresize_mask(ssback(:,:,i,l),[iniMTX iniMTX]*(2^j),(mask_temp(:,:,1,i))).*(mask_temp(:,:,1,i));
        end
        % for l=1:size(ssback,2)
        %     %starting points
        %     ITIstart(:,:,1,i,l)=qCEST_util_imresize_mask(paramss(:,:,1,i,l),[iniMTX iniMTX]*(2^j),mask_temp(:,:,1,i)).*mask_temp(:,:,1,i);
        % end
    end
    clear paramss
    paramss_temp=zeros(iniMTX*(2^j),iniMTX*(2^j),1, mslice,size(paramss0,1));
    for l=1:size(paramss0,2)
    paramss_temp(:,:,1,:,l)=repmat(paramss0(l),iniMTX*(2^j),iniMTX*(2^j),mslice);
    end
    paramss=paramss_temp;
    Zspec_fine=zeros(iniMTX*(2^j),iniMTX*(2^j),1, mslice,length(offsets0.target));
    Zspec_fit=zeros(iniMTX*(2^j),iniMTX*(2^j),1, mslice,length(offsets0.target));
    Zcurves=zeros(iniMTX*(2^j),iniMTX*(2^j),1, mslice,length(offsets0.freq),n_pools);
    rsq=zeros(iniMTX*(2^j),iniMTX*(2^j),1, mslice);
    
    zfit = qCEST_util_bounds(ITIstart,acq,1.1,fit_model,bnds);
    
    h = waitbar(0,['IDEAL',num2str(j),'/',num2str(floor(log2(Xphase/iniMTX))) ,'fitting...']);

    for i=1:mslice
        for m=1:iniMTX*(2^j)
            for n=1:iniMTX*(2^j)
                if mask_temp(m,n,1,i)>0
                    zfit1.fit_model = zfit.fit_model;
                    zfit1.start = qCEST_util_vec(zfit.start(m,n,1,i,:));
                    zfit1.lb = qCEST_util_vec(zfit.lb(m,n,1,i,:));
                    zfit1.ub = qCEST_util_vec(zfit.ub(m,n,1,i,:));
                    if isfield(acq,'T1img')
                        acq.T1 = T1_temp(m,n,1,i);
                    end
                    zfit1.lb(4:6) = ITIback(m,n,1,i,4:6);
                    zfit1.ub(4:6) = ITIback(m,n,1,i,4:6);
                    zfit1.start(4:6) = ITIback(m,n,1,i,4:6);
                    if [j,i,m,n]==[1,1,4,2]
                        [j,i,m,n]
                    end
                    spec_temp = squeeze(CESTZ_temp(m,n,i,:));
                    spec_temp(spec_temp>2) = 0;
                    spec_temp(spec_temp<0) = 0;
                    if mean(abs(CESTZ_all-spec_temp.'))<.25
                        [Zspec_final,offsets,paramss(m,n,1,i,:),rsq(m,n,1,i)]=qCEST_fitlib_Z_fit(offsets, squeeze(CESTZ_temp(m,n,i,:)), zfit1,interp_opts,acq);
                        Zspec_fine(m,n,1,i,:) = Zspec_final.Zspec_fine;
                        Zspec_fit(m,n,1,i,:) = Zspec_final.Zspec_finefit;
                        Zcurves(m,n,1,i,:,:) = Zspec_final.Zcurves;
                    end
                end
            end
            waitbar((iniMTX*(2^j)*(i-1)+m)/(mslice*iniMTX*(2^j)),h,['IDEAL',num2str(j),'/',num2str(floor(log2(Xphase/iniMTX))) ,' Fitting ',num2str(round((iniMTX*(2^j)*(i-1)+m)/(mslice*iniMTX*(2^j))*100)),'% completed...']);
            drawnow;
        end
    end

    close(h)

    clear Zspec_final CESTZ_temp mask_temp T1_temp ITIstart zfit zfit1 Zspec_fine Zspec_fit rsq paramss_temp ITIback
end
Zspec_fine=zeros(Xphase, Yphase,1, mslice,length(offsets0.target));
Zspec_fit=zeros(Xphase, Yphase,1, mslice,length(offsets0.target));
Zcurves=zeros(Xphase, Yphase,1, mslice,length(offsets0.freq),n_pools);
Zcurves_fine=zeros(Xphase, Yphase,1, mslice,length(offsets0.target),n_pools);
rsq=zeros(Xphase, Yphase,1, mslice);
for i=1:mslice
    for k=1:size(CESTZ,4)
        CESTZ_temp(:,:,i,k)=CESTZ(:,:,i,k).*mask(:,:,1,i);
    end
    for l=1:size(paramss0,2)
        %starting points
        ITIstart(:,:,1,i,l)=qCEST_util_imresize_mask(paramss(:,:,1,i,l),[Xphase Yphase],mask(:,:,1,i)).*mask(:,:,1,i);
    end
    if isfield(acq,'T1img')
        T1_temp(:,:,1,i)=qCEST_util_imresize_mask(acq.T1img(:,:,i),[Xphase Yphase],mask(:,:,1,i));
    end
end
clear paramss
paramss_temp=zeros(Xphase,Yphase,1, mslice,size(paramss0,2));
for l=1:size(paramss0,2)
    paramss_temp(:,:,1,:,l)=repmat(paramss0(l),Xphase,Yphase,mslice);
end
paramss=paramss_temp;
ITIlb=zeros(Xphase,Yphase,1, mslice,size(paramss0,2)/3);
ITIub=zeros(Xphase,Yphase,1, mslice,size(paramss0,2)/3);

zfit = qCEST_util_bounds(ITIstart,acq,1.1,fit_model,bnds);
h = waitbar(0,'IDEAL Final Fitting...');

for i=1:mslice
    for m=1:Xphase
        for n=1:Yphase
            if mask(m,n,1,i)>0
                zfit1.fit_model = zfit.fit_model;
                zfit1.start = qCEST_util_vec(zfit.start(m,n,1,i,:));
                zfit1.lb = qCEST_util_vec(zfit.lb(m,n,1,i,:));
                zfit1.ub = qCEST_util_vec(zfit.ub(m,n,1,i,:));

                zfit1.lb(4:6) = ssback(m,n,i,4:6);
                zfit1.ub(4:6) = ssback(m,n,i,4:6);
                zfit1.start(4:6) = ssback(m,n,i,4:6);

                if isfield(acq,'T1img')
                    acq.T1 = T1_temp(m,n,1,i);
                end
                [Zspec_final,offsets,paramss(m,n,1,i,:),rsq(m,n,1,i)]=qCEST_fitlib_Z_fit(offsets, squeeze(CESTZ_temp(m,n,i,:)), zfit1,interp_opts,acq);
                Zspec_fine(m,n,1,i,:) = Zspec_final.Zspec_fine;
                Zspec_fit(m,n,1,i,:) = Zspec_final.Zspec_finefit;
                Zcurves(m,n,1,i,:,:) = Zspec_final.Zcurves;
                Zcurves_fine(m,n,1,i,:,:) = Zspec_final.Zcurves_fine;
            end
        end
        waitbar((Xphase*(i-1)+m)/(mslice*Xphase),h,['IDEAL Final Fitting ',num2str(round((Xphase*(i-1)+m)/(mslice*Xphase)*100)),'% completed...']);
        drawnow;
    end
end
close(h)
clear CESTZ_temp mask_temp T1_temp ITIstart zfit zfit1 Zspec_final paramss_temp Zcurves

mask_squ = squeeze(mask);
% for i=1:length(offsets0.target)
    % CEST_temp=squeeze(Zspec_fine(:,:,1,:,i));
    % CEST_temp2=CEST_temp(:);
    % Zspec_fine1(i)=mean(CEST_temp2(mask_squ(:)>0));
    % clear CEST_temp CEST_temp2
    [spectra_mean,spectra_std] = qCEST_util_MeanOutImg(squeeze(Zspec_fine(:,:,1,:,i)),mask_squ);
    Zspec_fine1 = spectra_mean;
    % CEST_temp=squeeze(Zspec_fit(:,:,1,:,i));
    % CEST_temp2=CEST_temp(:);
    % Zspec_fit1(i)=mean(CEST_temp2(mask_squ(:)>0));
    % clear CEST_temp CEST_temp2
    [spectra_mean,spectra_std] = qCEST_util_MeanOutImg(squeeze(Zspec_fine(:,:,1,:,i)),mask_squ);
    Zspec_fit1 = spectra_mean;

    for n = 1:n_pools
        % CEST_temp=squeeze(Zcurves_fine(:,:,1,:,i,n));
        % CEST_temp2=CEST_temp(:);
        % Zcurves1(i,n)=mean(CEST_temp2(mask_squ(:)>0));
        % clear CEST_temp CEST_temp2
        [spectra_mean,spectra_std] = qCEST_util_MeanOutImg(squeeze(Zcurves_fine(:,:,1,:,:,n)),mask_squ);
        Zcurves1(:,n) = spectra_mean;
    end
% end
close(Z_fig)
%%%% Check fitting quality of final global Z-spectrum  %%%%%%%%%%
Z_fig2 = figure;
subplot (211)
plot(offsets0.target,Zcurves1);hold on
% colororder(turbo(n_pools))
plot(offsets.freq,(1-CESTZ_all),'k.','MarkerSize',15);
plot(offsets0.target,(1-Zspec_fine1),'k.','MarkerSize',8);
plot(offsets0.target,(1-Zspec_fit1),'-k');
plot(offsets0.target,squeeze(Zcurves1(:,1)+Zcurves1(:,2)),'r.','MarkerSize',8);
axis square
xlabel('Frequency Offset [ppm]', 'FontSize',12,'FontName','Trebuchet MS');ylabel('I/I_0', 'FontSize',12,'FontName','Trebuchet MS');
axis([-6 6 0 1]);set(gca,'XDir','reverse');
subplot (212)
plot(offsets0.target,Zspec_fine1-Zspec_fit1,'r');axis square
xlabel('Frequency Offset [ppm]', 'FontSize',12,'FontName','Trebuchet MS');ylabel('Residual', 'FontSize',12,'FontName','Trebuchet MS');
axis([-6 6 -0.02 0.02]);set(gca,'XDir','reverse');
   
toc
   
Z_fig3 = figure;
for n = 1:n_pools
    subplot(n_pools,1,n), montage(paramss(:,:,1,:,3*n-2).*mask,'Size',[1 mslice]);title(['Pool' num2str(n)] ,'FontSize',12,'FontName','Trebuchet MS');colormap jet;colorbar
end
Z_fig4 = figure;
montage(rsq.*mask,'Size',[1 mslice]);title('Goodneparamss of fit (R^{2})' ,'FontSize',12,'FontName','Trebuchet MS');caxis([0.99 1]);colormap jet;colorbar

close(Z_fig2)
close(Z_fig3)
close(Z_fig4)

for i = 1:size(paramss,ndims(paramss))
    paramss(:,:,:,:,i) = paramss(:,:,:,:,i).*mask;
end

[Xphase,Yphase,i,mslice] = size(mask_orig);
paramss2 = zeros(Xphase,Yphase,i,mslice,size(paramss,ndims(paramss)));

if Xphase>Yphase
    ndiff = Xphase-Yphase;        
    paramss2 = paramss(:,floor(ndiff/2)+1:floor(ndiff/2)+Yphase,:,:,:);    
    paramss = paramss2;    
    clear paramss2 mask_orig 
elseif Yphase>Xphase
    ndiff = Yphase-Xphase;        
    paramss2 = paramss(floor(ndiff/2)+1:floor(ndiff/2)+Xphase,:,:,:,:);    
    paramss = paramss2;    
    clear paramss2 mask_orig     
end
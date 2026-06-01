function [Z,data] = qCEST_qfcn_summaryfig_data2(Z,data,name,output_path)


hdr_names = fieldnames(Z.data.CEST);

for j = 1:length(hdr_names)
    if length(hdr_names)==1
        j_output_path = output_path;
    else
        j_output_path = [output_path,'\',hdr_names{j}];
        mkdir(j_output_path);
    end

    tissue_mask = Z.data.masks.all;
    tissue_mask(Z.data.T.T1_s>2.5) = 0;
    Z.data.masks.tissue = tissue_mask;
    
    

    offsets(:,j) = Z.hdr.CEST.(hdr_names{j}).offsets_c_ppm.';
    offsets_target(:,j) = linspace(min(offsets(:,j)),max(offsets(:,j)),...
        round(10*(max(offsets(:,j))-min(offsets(:,j)))/(offsets(2,j)-offsets(1,j))+1)).';

    [im_mean,im_std] = qCEST_util_MeanOutImg(Z.data.CEST.(hdr_names{j}).Zquass,Z.data.masks.tissue);
    Zq(:,j) = im_mean.';
    Zq_fine(:,j) = interp1(offsets(:,j), Zq(:,j), offsets_target(:,j));
    clear im_mean im_std

    [ss_mean,ss_std] = qCEST_util_MeanOutImg(Z.data.qCEST.(hdr_names{j}).MoBaSS,Z.data.masks.tissue);
    acqp(1) = 1;
    acqp(2) = ss_mean(2);
    acqp(3) = Z.hdr.acq.(hdr_names{j}).B0_T;
    acqp(4) = Z.hdr.CEST.(hdr_names{j}).B1_uT;
    acqp(5) = ss_mean(3);
    Zq_fit(:,j) = qCEST_fcn_eqR(ss_mean(4:end),offsets_target(:,j),acqp)+ss_mean(1).*ones(size(offsets_target(:,j).'));
    [T1_mean,T1_std] = qCEST_util_MeanOutImg(Z.data.T.T1_s,Z.data.masks.tissue);
    Zq_curves(:,:,j) = qCEST_util_evalcurve(ss_mean,offsets_target(:,j),Z.hdr.CEST.(hdr_names{j}),'Model_based')./T1_mean;
    data.(name).(hdr_names{j}).ss = ss_mean;
    data.(name).(hdr_names{j}).T1 = T1_mean;
    clear T1_mean T1_std ss_mean ss_std

    Zimg_lab = Z.data.qCEST.(hdr_names{j}).Zlab;
    Zimg_q = Z.data.CEST.(hdr_names{j}).Zquass;
    Zimg_AREX = Z.data.qCEST.(hdr_names{j}).AREX;
    Zimg_AREX(isnan(Zimg_lab)) = 0;
    Zimg_AREX(~isfinite(Zimg_lab)) = 0;
    Zimg_AREX((Zimg_lab)==0) = 0;
    Zimg_AREX(isnan(Zimg_q)) = 0;
    Zimg_AREX(~isfinite(Zimg_q)) = 0;
    Zimg_AREX((Zimg_q)==0) = 0;
    Zimg_AREX(abs(Zimg_AREX)>2) = 0;
    [Zlab_mean,Zlab_std] = qCEST_util_MeanOutImg(Zimg_lab,Z.data.masks.tissue);
    Zlab(:,j) = Zlab_mean;
    [AREX_mean,AREX_std] = qCEST_util_MeanOutImg(Zimg_AREX,Z.data.masks.tissue);
    AREX_mean(abs(offsets(:,j))<0.5*sqrt(30)*acqp(4)/acqp(3)) = 0;
    AREX(:,j) = AREX_mean;
    clear AREX_mean AREX_std

    Zfig = figure;
    set(gcf,'units','normalized','outerposition',[0 0 1 1])
    tfig_parent = tiledlayout(1,3);
    % nexttile(tfig_parent,[1,1]); axis off
    tfig_1 = tiledlayout(tfig_parent,2,1);
    nexttile(tfig_1)
    plot(offsets(:,j),Zq(:,j),'k.','MarkerSize',15);
    hold on
    plot(offsets_target(:,j),Zq_fit(:,j),'-k');
    axis square
    xlabel('Frequency Offset [ppm]', 'FontSize',12,'FontName','Trebuchet MS');ylabel('I/I_0', 'FontSize',12,'FontName','Trebuchet MS');
    axis([-6 6 0 1]);set(gca,'XDir','reverse');
    nexttile(tfig_1)
    plot(offsets_target(:,j),Zq_fine(:,j)-Zq_fit(:,j),'r');axis square
    xlabel('Frequency Offset [ppm]', 'FontSize',12,'FontName','Trebuchet MS');ylabel('Residual', 'FontSize',12,'FontName','Trebuchet MS');
    axis([-6 6 -0.02 0.02]);set(gca,'XDir','reverse');
    nexttile(tfig_parent,[1,2]); axis off
    tfig_2 = tiledlayout(tfig_parent,2,1);
    tfig_2.Layout.Tile = 2;
    nexttile(tfig_2)
    plot(offsets_target(:,j),Zq_curves(:,2:5,j));
    axis square
    xlabel('Frequency Offset [ppm]', 'FontSize',12,'FontName','Trebuchet MS');ylabel('CEST Peak [s^{-1}]', 'FontSize',12,'FontName','Trebuchet MS');
    max_curve = max(max(Zq_curves(:,2:5,j)));
    curve_dec = -floor(log10(max_curve));
    % min_curve = min(min(Zq_curves(:,2:5,j)));
    % curve_inc = -ceil(log10(min_curve));
    axis([-6 6 0 ceil(5*max_curve*10^curve_dec)/(5*10^curve_dec)]);set(gca,'XDir','reverse');
    nexttile(tfig_2)
    plot(offsets(:,j),AREX(:,j));
    axis square
    xlabel('Frequency Offset [ppm]', 'FontSize',12,'FontName','Trebuchet MS');ylabel('AREX [s^{-1}]', 'FontSize',12,'FontName','Trebuchet MS');
    max_AREX = max(AREX(abs(offsets(:,j))>1,j));
    AREX_dec = -floor(log10(max_AREX));
    % min_AREX = min(AREX(abs(offsets(:,j))>1,j));
    % AREX_inc = -ceil(log10(-min_AREX));
    % axis([-6 6 floor(5*min_AREX*10^AREX_inc)/(5*10^AREX_inc) ceil(5*max_AREX*10^AREX_dec)/(5*10^AREX_dec)]);set(gca,'XDir','reverse');
    axis([-6 6 0 ceil(5*max_AREX*10^AREX_dec)/(5*10^AREX_dec)]);set(gca,'XDir','reverse');
    tfig_3 = tiledlayout(tfig_parent,4,1);
    tfig_3.Layout.Tile = 3;
    if ndims(Z.data.masks.all)==2
        for k = 1:4
            nexttile(tfig_3)
            max_curve = max(max(Z.data.qCEST.(hdr_names{j}).MoBaSS(end:-1:1,:,3*k+1).*Z.data.masks.tissue(end:-1:1,:)./Z.data.T.T1_s(end:-1:1,:)));
            curve_dec = -floor(log10(max_curve));
            imshow(Z.data.qCEST.(hdr_names{j}).MoBaSS(end:-1:1,:,3*k+1).*Z.data.masks.all(end:-1:1,:)./Z.data.T.T1_s(end:-1:1,:));title(['Pool' num2str(k)] ,'FontSize',12,'FontName','Trebuchet MS');caxis([0 0.8*ceil(max_curve*10^(curve_dec+1))/(10^(curve_dec+1))]);colormap jet;colorbar
        end
    elseif ndims(Z.data.masks.all)==3
        for k = 1:4
            nexttile(tfig_3)
            max_curve = max(max(max(Z.data.qCEST.(hdr_names{j}).MoBaSS(end:-1:1,:,:,3*k+1).*Z.data.masks.tissue(end:-1:1,:,:)./Z.data.T.T1_s(end:-1:1,:,:))));
            curve_dec = -floor(log10(max_curve));
            montage(Z.data.qCEST.(hdr_names{j}).MoBaSS(end:-1:1,:,:,3*k+1).*Z.data.masks.all(end:-1:1,:,:)./Z.data.T.T1_s(end:-1:1,:,:),'Size',[1 size(Z.data.masks.all,ndims(Z.data.masks.all))]);title(['Pool' num2str(k)] ,'FontSize',12,'FontName','Trebuchet MS');caxis([0 0.8*ceil(max_curve*10^(curve_dec+1))/(10^(curve_dec+1))]);colormap jet;colorbar
        end
    end
    title(tfig_parent,['Output Summary of qCEST processing for ',hdr_names{j},' Z-spectra'], 'FontSize',20,'FontName','Trebuchet MS') 
    set(Zfig,'PaperOrientation','landscape');
    set(Zfig,'PaperUnits','normalized');
    set(Zfig,'PaperPosition', [0 0 1 1]);
    saveas(Zfig,[j_output_path,'\Summary_Report_',hdr_names{j},'.pdf'])

    data.(name).(hdr_names{j}).Zq = Zq(:,j);
    data.(name).(hdr_names{j}).Zlab = Zlab(:,j);
    data.(name).(hdr_names{j}).Zq_fine = Zq_fine(:,j);
    data.(name).(hdr_names{j}).Zq_fit = Zq_fit(:,j);
    data.(name).(hdr_names{j}).Zq_curves = Zq_curves(:,:,j);
    data.(name).(hdr_names{j}).AREX = AREX(:,j);
    data.(name).(hdr_names{j}).offsets = offsets(:,j);
    data.(name).(hdr_names{j}).offsets_target = offsets_target(:,j);
    
end

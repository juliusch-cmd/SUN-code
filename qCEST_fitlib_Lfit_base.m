function [Zspec_fine,Zspec_fit,Zcurves,ss,rsq]=qCEST_fitlib_Lfit_base(freq, Zspec, fine_freq,start, lb,ub,csaps_smooth,interp_pnts)
warning off; %#ok<*WNOFF>
% six pool lorentzian fit
peak_val = min(Zspec(:));
Zspec = (Zspec-(peak_val).*ones(size(Zspec)))./(1-peak_val);

if size(Zspec,1)~=length(Zspec)
    Zspec = Zspec.';
end

if size(freq)~=size(Zspec)
    freq = freq.';
end



opts = optimset('Display','off');
% Zspec_fine= csaps(freq, Zspec, csaps_smooth, fine_freq);
f_fpl = @(m, f) (multiL_eq_base_JJC(m,f));
ss = lsqcurvefit(f_fpl, start, freq, 1-Zspec, lb, ub,opts);

Zspec_fine= csaps(freq, Zspec, csaps_smooth, fine_freq);
% Zwater =ss(1)./(1+4*((fine_freq-ss(3))/ss(2)).^2);%water
% ZMT =ss(4)./(1+4*((fine_freq-ss(6))/ss(5)).^2);%MT
% Zamide =ss(7)./(1+4*((fine_freq-ss(9))/ss(8)).^2);%amide
% ZNOE =ss(10)./(1+4*((fine_freq-ss(12))/ss(11)).^2);%NOE
% ZNOE2 =ss(13)./(1+4*((fine_freq-ss(15))/ss(14)).^2);%NOE2
% Zguan =ss(16)./(1+4*((fine_freq-ss(18))/ss(17)).^2);%guan
% Zamine =ss(19)./(1+4*((fine_freq-ss(21))/ss(20)).^2);%amine
Zcurves = zeros(length(fine_freq),(length(ss)-1)/3);
for n = 1:(length(ss)-1)/3
    Zcurves(:,n) = L_eq_JJC(ss(n*3-1),ss(n*3),ss(3*n+1), fine_freq);
end

Zspec_fit0 =sum(Zcurves,2);

% Computing R2 from Fits
Zspec_fit=squeeze(1-Zspec_fit0);
if size(squeeze(Zspec_fine))~=size(squeeze(Zspec_fit))
    Zspec_fit = Zspec_fit.';
end
yresid = squeeze(Zspec_fine(1:interp_pnts:end)) - squeeze(Zspec_fit(1:interp_pnts:end));
SSresid = sum(yresid.^2);
SStotal = (length(Zspec)-1) * var(Zspec);
rsq = 1 - SSresid/SStotal;

if size(Zspec_fine,1)~=length(Zspec_fine)
    Zspec_fine = Zspec_fine.';
end

if size(Zspec_fit)~=size(Zspec_fine)
    Zspec_fit = Zspec_fit.';
end

% Zspec_fit = 1-Zspec_fit;

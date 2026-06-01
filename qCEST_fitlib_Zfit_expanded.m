function [Zspec_final,offsets,ss,rsq]=qCEST_fitlib_Zfit_expanded(offsets, Zspec, zfit,interp_opts,acq)
warning off; %#ok<*WNOFF>
opts = optimset('Display','off');
csaps_smooth = interp_opts.csaps_smooth;
interp_pnts = interp_opts.interp_pnts;

% R1 = 1/acq.T1;
% B1_uT = acq.B1_uT;
% B0_T = acq.B0_T;
% gamma = 42.5774785;

start = zfit.start;
lb = zfit.lb;
ub = zfit.ub;
fit_model = zfit.fit_model;

% if strcmp(fit_model,'Lorentzian')
%     Zspec = qCEST_util_Zbase(Zspec);
% end
freq = qCEST_util_vec(offsets.freq);
fit_freq = qCEST_util_vec(offsets.fit);
fine_freq_step=(freq(2)-freq(1))/interp_pnts;
target_freq = freq(1):fine_freq_step:freq(end);
offsets.target = target_freq;
Zspec_fit= qCEST_util_vec(interp1(freq, Zspec, fit_freq));

fit_freq(~isfinite(Zspec_fit)) = [];
Zspec_fit(~isfinite(Zspec_fit)) = [];
fit_freq(isnan(Zspec_fit)) = [];
Zspec_fit(isnan(Zspec_fit)) = [];

f_fpl = @(m, f) fit_fcn(m,acq,f,fit_model);
ss = lsqcurvefit(f_fpl, start, fit_freq, Zspec_fit, lb, ub,opts);

Zspec_final.Zspec_fine= qCEST_util_vec(interp1(freq, Zspec, target_freq));
Zspec_final.Zcurves = qCEST_util_evalcurve(ss,freq,acq,fit_model);
Zspec_final.Zcurves_fine = qCEST_util_evalcurve(ss,target_freq,acq,fit_model);
Zspec_final.Zspec_fit = qCEST_util_vec(fit_fcn(ss,acq,freq,fit_model));
Zspec_final.Zspec_finefit = qCEST_util_vec(fit_fcn(ss,acq,target_freq,fit_model));
Zspec_final.Zspec = qCEST_util_vec(Zspec);

yresid = qCEST_util_vec(Zspec_fit) - qCEST_util_vec(fit_fcn(ss,acq,fit_freq,fit_model));
SSresid = sum(yresid.^2);
SStotal = (length(Zspec_fit)-1) * var(qCEST_util_vec(Zspec_fit));
rsq = 1 - SSresid/SStotal;

function Z = fit_fcn(ss,acq,x,fit_model)

if strcmp(fit_model,'Lorentzian')
    Z = qCEST_fcn_eqL(ss,x);
elseif strcmp(fit_model,'Model_based')
    acqp(1) = 1/acq.T1;
    acqp(2) = ss(2);
    acqp(3) = acq.B0_T;
    acqp(4) = acq.B1_uT;
    acqp(5) = ss(3);
    Z = qCEST_fcn_eqR(ss(4:end),x,acqp)+ss(1).*ones(size(x));
elseif strcmp(fit_model,'AROSE')
    Z = qCEST_fcn_eqL_2(ss,x);
end

Z = qCEST_util_vec(Z);

function [Zspec_final,offsets,ss,rsq,flag]=qCEST_initqfcn_iterate(img_data,msk,freq,acq,interp_opts,fit_model,bnds)

[spectra_mean,spectra_std] = qCEST_util_MeanImg(img_data,msk);
start = qCEST_initfit_startpts(acq.MT,acq.delta,fit_model);
if isfield(acq,'T1img')
    [T1_mean,T1_std] = qCEST_util_MeanImg(acq.T1img,msk);
    acq.T1 = T1_mean;
end

[Zspec_final,offsets,ss,rsq,flag]=qCEST_qfcn_iterate(spectra_mean,start,freq,acq,interp_opts,fit_model,bnds);

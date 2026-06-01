function ss = qCEST_initfit_startpts(MT,delta,fit_model)

n_delta = length(delta);

if strcmp(fit_model,'Lorentzian')
    ss = zeros(1,3*(n_delta+1));
    ss(1) = 0.8;
    ss(2) = 1.4;
    ss(4:3:end) = 0.05;
    ss(5:3:end) = 0.2;
    ss(6:3:end) = delta;
    if MT==1
        ss(5) = 25;
    end
elseif strcmp(fit_model,'Model_based')
    ss = zeros(1,3*(n_delta+1));
    ss(2) = 30;
    ss(4:3:end) = 0.05;
    ss(5:3:end) = 0.2;
    ss(6:3:end) = delta;
    if MT==1
        ss(5) = 25;
    end
end
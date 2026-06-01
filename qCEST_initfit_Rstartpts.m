function ss = qCEST_initfit_Rstartpts(MT,delta)

n_delta = length(delta);

ss = zeros(1,3*(n_delta+1));

ss(2) = 30;
ss(4:3:end) = 0.05*100;
ss(5:3:end) = 1;
ss(6:3:end) = delta;

if MT==1
    ss(5) = 25;
end
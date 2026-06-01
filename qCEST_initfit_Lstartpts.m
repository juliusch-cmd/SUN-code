function ss = qCEST_initfit_Lstartpts(MT,delta)

n_delta = length(delta);

ss = zeros(1,3*(n_delta+1));

ss(1) = 0.8; ss(2) = 1.4;
ss(4:3:end) = 0.05;
ss(5:3:end) = 1;
ss(6:3:end) = delta;

if MT==1
    ss(5) = 25;
end
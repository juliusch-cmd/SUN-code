function amp = qCEST_fcn_ReqR(Z,freq,ss_MT,delta,acq)

R1 = 1/acq.T1;
R2 = ss_MT(2);
gamma = 42.5774785;
B0 = acq.B0_T;
w = acq.B1_uT.*gamma*2*pi();
amp = zeros(size(delta));
Z_d= qCEST_util_vec(interp1(freq, Z, delta));
acqp(1) = R1;
acqp(2) = ss_MT(2);
acqp(3) = B0;
acqp(4) = acq.B1_uT;
acqp(5) = ss_MT(3);
Z_mt = qCEST_fcn_eqR(ss_MT(4:end),delta,acqp)+ss_MT(1).*ones(size(delta));

for d = 1:length(delta)
    o = qCEST_util_vec((delta(d)-ss_MT(3)).*B0.*gamma*2*pi());
    
    
    % L = zeros(length(o),(length(ss_MT))/3);
    
    % for n = 2:length(ss_MT)/3
    %     L(:,n) = qCEST_fcn_lorentzian(ss_MT(n*3-2),ss_MT(n*3-1),ss_MT(n*3),qCEST_util_vec(delta(d)));
    % end
    
    % L_Rex = qCEST_util_vec(sum(L,2));
    
    amp(d) = (Z_d(d)^-1-Z_mt(d)^-1)*((R1.*o.^2))/(o.^2+w.^2);
    %% (R1.*o.^2)./(Z-ss1)-(R1.*o.^2+R2.*w.^2)/(o.^2+w.^2)-L
end
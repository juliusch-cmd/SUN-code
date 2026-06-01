function Z = qCEST_fcn_eqR(ss,x,acqp)

R1 = acqp(1);
R2 = acqp(2);
gamma = 42.5774785;
B0 = acqp(3);
w = acqp(4).*gamma*2*pi();
o = qCEST_util_vec((x-acqp(5)).*B0.*gamma*2*pi());

L = zeros(length(o),(length(ss))/3);

for n = 1:length(ss)/3
    L(:,n) = qCEST_fcn_lorentzian(ss(n*3-2),ss(n*3-1),ss(n*3),qCEST_util_vec(x));
end

L_Rex = qCEST_util_vec(sum(L,2));

Z = (R1.*o.^2)./(R1.*o.^2+R2.*w.^2+L_Rex.*(o.^2+w.^2));
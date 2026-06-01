function Z = qCEST_fcn_eqL(ss,x)
L = zeros(length(x),(length(ss))/3);
for n = 1:length(ss)/3
    L(:,n) = qCEST_fcn_lorentzian(ss(n*3-2),ss(n*3-1),ss(n*3),x);
end

Z = 1-sum(L,2);
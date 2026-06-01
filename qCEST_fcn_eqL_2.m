function Z = qCEST_fcn_eqL_2(ss,x)
L = zeros(length(x),(length(ss)-1)/3);
for n = 1:(length(ss)-1)/3
    L(:,n) = qCEST_fcn_sq_lorentzian(ss(n*3-2),ss(n*3-1),ss(n*3),x);
end

Z = sum(L,2)+ss(end);
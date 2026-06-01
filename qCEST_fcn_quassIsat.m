function Isat = qCEST_fcn_quassIsat(R1rho,B1_uT,offsets_ppm,B0,R1w,Td,Ts1,Ts2,Tdl,N_slices,slice_no,NA)

Zss = (R1w*(qCEST_fcn_cos2(B1_uT,offsets_ppm,B0)))./qCEST_util_vec(R1rho);

N_tot = zeros(size(N_slices));
for n = 1:length(N_slices)
    N_tot(n) = sum(N_slices(1:n));
end

i = 1+max(find(N_tot<slice_no));
if isempty(i)
    i=1;
end

Isat = (1-exp(-R1w*((Td)+Tdl*(slice_no-i)))-Zss).*exp(-R1rho.*(Ts1+Ts2.*(i-1)))+...
    Zss.*(1+(NA-1).*(1-exp(-R1rho.*length(N_slices).*Ts2)));

Isat = qCEST_util_vec(Isat);

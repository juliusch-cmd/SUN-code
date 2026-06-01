function I0 = qCEST_fcn_quassI0(R1w,Td,Ts1,Ts2,Tdl,N_slices,slice_no,NA)

N_tot = zeros(size(N_slices));
for n = 1:length(N_slices)
    N_tot(n) = sum(N_slices(1:n));
end

i = 1+max(find(N_tot<slice_no));
if isempty(i)
    i=1;
end

I0 = (1-exp(-R1w*((Td+Ts1)+Ts2*(i-1)+Tdl*(slice_no-i))))+...
    (NA-1).*(1-exp(-R1w*(length(N_slices)*Ts2+(sum(N_slices)-length(N_slices))*Tdl)));


function [Zq,t1rho,AREX] = qCEST_util_quass(Zspec,CEST_hdr,acq_hdr,Relaxation,z)

% parameter set up
R1w = 1/Relaxation.T1;

I0 = qCEST_fcn_quassI0(R1w,acq_hdr.Trec,CEST_hdr.Tsat1,CEST_hdr.Tsat2,acq_hdr.Pld,acq_hdr.N_slices,acq_hdr.slc_order(z),acq_hdr.NA);
Isat = qCEST_util_vec(I0.*Zspec);

Y = Isat;
X = CEST_hdr.offsets_ppm;
X(isnan(Y)) = [];
Y(isnan(Y)) = [];

% lsqnonlin fitting
fun = @(T1rho)qCEST_fcn_quassIsat(T1rho.^(-1),CEST_hdr.B1_uT,X,acq_hdr.B0_T,R1w,acq_hdr.Trec,CEST_hdr.Tsat1,CEST_hdr.Tsat2,acq_hdr.Pld,acq_hdr.N_slices,acq_hdr.slc_order(z),acq_hdr.NA)-Y;
x0 = 0.5*Relaxation.T1*ones(size(Y));
ub = Relaxation.T1*ones(size(Y));
lb = zeros(size(Y));
options = optimoptions('lsqnonlin','Display','off');
T1rho1 = lsqnonlin(fun,x0,lb,ub,options);
r1rho1 = qCEST_util_vec(1./T1rho1);

Zq = zeros(size(CEST_hdr.offsets_ppm));Zq(:) = NaN;
t1rho = zeros(size(CEST_hdr.offsets_ppm));t1rho(:) = NaN;
AREX = zeros(size(CEST_hdr.offsets_ppm));AREX(:) = NaN;
% results
if (nargout < 2)    
    Zq(ismember(CEST_hdr.offsets_ppm,X)) = R1w./r1rho1.*qCEST_fcn_cos2(CEST_hdr.B1_uT,X,acq_hdr.B0_T);
else
    Zq(ismember(CEST_hdr.offsets_ppm,X)) = R1w./r1rho1.*qCEST_fcn_cos2(CEST_hdr.B1_uT,X,acq_hdr.B0_T);
    t1rho(ismember(CEST_hdr.offsets_ppm,X)) = 1./r1rho1;
    AREX(ismember(CEST_hdr.offsets_ppm,X)) = r1rho1./qCEST_fcn_cos2(CEST_hdr.B1_uT,X,acq_hdr.B0_T);
end
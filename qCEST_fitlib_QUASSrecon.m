function [new_zspect,t1rho,AREX] = qCEST_fitlib_QUASSrecon(Zspec,offsets,B1_uT,Ts1,Ts2,Td,delay,N_slab_slice,T1,B0)

% parameter set up
gamma = 42.5756;    % MHz/T
dw = offsets*B0*gamma;    % Hz
theta = atan(gamma*B1./dw);
T1w = T1;
R1w = 1/T1w;

Zspec = qCEST_util_vec(Zspec);
offsets = qCEST_util_vec(offsets);

% zspect1 = (1-exp(-R1w*(Ts+Td)))/(1-exp(-R1w*Td))*zspect;
zspect1 = (((1-exp(-R1w*(Ts+Td+delay)))*zspect-(1-exp(-R1w*delay)))/exp(-R1w*delay))/(1-exp(-R1w*Td));

% lsqnonlin fitting
fun = @(T1rho)exp(-Ts./T1rho)+R1w*cos(theta).^2./((1-exp(-R1w*Td))./T1rho).*(1-exp(-Ts./T1rho))-zspect1;
x0 = 0.5*T1w*ones(size(zspect));
ub = T1w*ones(size(zspect));
lb = zeros(size(zspect));
options = optimoptions('lsqnonlin','Display','off');
T1rho1 = lsqnonlin(fun,x0,lb,ub,options);
r1rho1 = 1./T1rho1;

% results
if (nargout < 2) 
    new_zspect = R1w./r1rho1.*cos(theta).^2;
else
    new_zspect = R1w./r1rho1.*cos(theta).^2;
    t1rho = 1./r1rho1;
    AREX = r1rho1./cos(theta).^2;
end
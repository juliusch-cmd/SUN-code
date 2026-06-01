function Z = qCEST_Zfcn_eqR(ss,x,acq)

acqp(1) = 1/acq.T1;
acqp(2) = ss(2);
acqp(3) = acq.B0_T;
acqp(4) = acq.B1_uT;
acqp(5) = ss(3);
Z = qCEST_fcn_eqR(ss(4:end),x,acqp)+ss(1).*ones(size(x));
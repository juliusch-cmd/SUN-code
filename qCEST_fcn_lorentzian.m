function L = qCEST_fcn_lorentzian(amplitude,linewidth,offset, x)


s = linewidth/2;
A = amplitude*s*pi();

L = (A/pi()).*(s./((x-offset).^2+s^2));

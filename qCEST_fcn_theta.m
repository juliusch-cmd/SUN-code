function theta = qCEST_fcn_theta(B1_uT,offsets_ppm,B0)

theta = atan(abs((B1_uT)./((offsets_ppm.*B0))));
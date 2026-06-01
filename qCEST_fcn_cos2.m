function cos2 = qCEST_fcn_cos2(B1_uT,offsets_ppm,B0)

cos2 = (offsets_ppm.^2)./((B1_uT/B0).^2+offsets_ppm.^2);
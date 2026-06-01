function tan2 = qCEST_fcn_tan2(B1_uT,offsets_ppm,B0)

tan2 = (B1_uT.^2)./((offsets_ppm.*B0).^2);
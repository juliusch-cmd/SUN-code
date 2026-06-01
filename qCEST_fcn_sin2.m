function sin2 = qCEST_fcn_sin2(B1_uT,offsets_ppm,B0)

sin2 = (B1_uT.^2)./((offsets_ppm.*B0).^2+B1_uT.^2);
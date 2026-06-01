function Z = qCEST_initparam_T1(T1_raw,TI_s,mask)

Z.data.masks.all = mask;
Z.data.T.T1_raw = T1_raw;
Z.hdr.T.TI_s = TI_s; % list of all inversion times in s


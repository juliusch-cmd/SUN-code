function Z = qCEST_initparam_CEST(Zapp_raw,B1_uT,offsets_ppm,B0_T,Tsat1,Tsat2,NA,slc_order,Trec,Pld,N_slices)

fld = ['Z',num2str(floor(B1_uT)),'p',num2str(floor(rem(B1_uT,1)*100))];

Z.hdr.CEST.(fld).B1_uT = B1_uT;
Z.data.CEST.(fld).Zapp_raw = Zapp_raw;
Z.hdr.CEST.(fld).offsets_ppm = offsets_ppm;
Z.hdr.acq.(fld).B0_T = B0_T;
Z.hdr.CEST.(fld).Tsat_s(1) = Tsat1;
Z.hdr.CEST.(fld).Tsat_s(2) = Tsat2; % this may be 0 if it is CEST1
Z.hdr.acq.(fld).NA = NA;
Z.hdr.acq.(fld).slc_order = slc_order; % vector with slice ordering starting with 0
Z.hdr.acq.(fld).Trec = Trec;
Z.hdr.acq.(fld).Pld = Pld;
Z.hdr.acq.(fld).N_slices = N_slices; % this is a vector with number of slices per slab in each vertice (one number for CEST 1)



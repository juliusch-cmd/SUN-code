function [acq_hdr,CEST_hdr] = SUN2_CESTZnii_JJC(param_path,img_path,filenum,output,mask)

image = aedes_read_nifti([img_path,'rmc_img',num2str(filenum),'.nii']);
img = squeeze(image.FTDATA);
img = img(end:-1:1,end:-1:1,:,:);
% img = permute(squeeze(image),[2 1 3 4]);

method = readBrukerParamFile([param_path,num2str(filenum),'/method']);

CEST_hdr.B1_uT = method.SUN_MTPower;
CEST_hdr.offsets_ppm = method.SUN_FreqOffset_List.*method.SUN_InitFreq./method.SUN_FreqOffset_List(1);
CEST_hdr.Tsat1 = method.SUN_MTDuration;
CEST_hdr.Tsat2 = method.SUN_MTDuration2;
acq_hdr.NA = method.PVM_NAverages;
acq_hdr.slice_order = method.PVM_ObjOrderList;
acq_hdr.Td = method.PVM_RepetitionTime/1000;
acq_hdr.slice_delay = 2*method.EchoTime/1000;
acq_hdr.N_slices = method.SUN_slices;
acq_hdr.B0_T = method.SUN_FreqOffset_List(1)/method.SUN_InitFreq/42.5756;

img_S0 = squeeze(img(:,:,:,1));
% thr = max(img_S0(:)).*thresh;
[dx,dy,dz,dt] = size(img);

Z_img = zeros(dx,dy,dz,dt-1);
mdl = fittype('abs(b*(1-2*exp(-x/a)))','indep','x');

for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if mask(x,y,z)>0
                Z_img(x,y,z,:) = squeeze(img(x,y,z,2:end)./img_S0(x,y,z));                
                
            end
        end
    end
end

Z_img(isnan(Z_img))=0;
Z_img(~isfinite(Z_img))=0;

aedes_write_nifti(Z_img,strcat(img_path,'Z_',output,'.nii'));


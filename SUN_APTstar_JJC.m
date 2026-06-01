function SUN_APTstar_JJC(img_path,target_file,offsets,thresh)

files.B0 = 'B0_WASSR';
files.S0 = 'S0';
files.input = target_file;
files.output = 'xAPTstar';

freq.freq = offsets;
freq.target = [3,3.6,4.2];

img_correct = SUN_correction_JJC(img_path,files,freq,thresh);
img_APTstar = squeeze(0.5*(img_correct(:,:,:,1)+img_correct(:,:,:,3))-img_correct(:,:,:,2));
aedes_write_nifti(100.*img_APTstar,[img_path,'APTstar.nii']);
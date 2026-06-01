function SUN_pHenH_JJC(img_path,target_file,offsets,thresh)

files.B0 = 'B0_WASSR';
files.S0 = 'S0';
files.input = target_file;
files.output = 'xpHenH';

freq.freq = offsets;
freq.target = [2,3.6];

img_correct = SUN_correction_JJC(img_path,files,freq,thresh);
img_pHenH = img_correct(:,:,:,2)-img_correct(:,:,:,1);
aedes_write_nifti(100.*img_pHenH,[img_path,'pHenH.nii']);
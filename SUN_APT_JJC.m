function SUN_APT_JJC(img_path,target_file,offsets,thresh)

files.B0 = 'B0_WASSR';
files.S0 = 'S0';
files.input = target_file;
files.output = 'xAPTstar';

freq.freq = offsets;
freq.target = [-3.6,3.6];

img_correct = SUN_correction_JJC(img_path,files,freq,thresh);
img_APT = img_correct(:,:,:,1)-img_correct(:,:,:,2);
img_MMTR = 1-(img_correct(:,:,:,1)+img_correct(:,:,:,2))./2;
aedes_write_nifti(100.*img_APT,[img_path,'APT.nii']);
aedes_write_nifti(100.*img_MMTR,[img_path,'MMTR.nii']);
aedes_write_nifti(img_correct,[img_path,'xAPT.nii']);
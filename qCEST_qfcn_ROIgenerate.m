function Z = qCEST_qfcn_ROIgenerate(Z,output_path)

ROI.all = Z.data.masks.all;

if contains(Z.hdr.exp,'stroke')
    % hdr_seg.thresh = [0.85 1.2];hdr_seg.min_size = 20;
    hdr_seg.thresh = [0.8 1.2];hdr_seg.min_size = 20; img = Z.data.DWI.ADC;
elseif contains(Z.hdr.exp,'tumor')
    hdr_seg.thresh = [1.6 1.2];hdr_seg.min_size = 20; img = Z.data.DWI.ADC;
elseif contains(Z.hdr.exp,'follow-up')
    hdr_seg.thresh = [2 1.2];hdr_seg.min_size = 40; img = Z.data.T.T2;
end


ROI = qCEST_util_ROIsegment(img,ROI,hdr_seg);
ROI = util_ROI_divide_JJC(ROI);

if length(find(ROI.left.*ROI.lesion==1))>length(find(ROI.right.*ROI.lesion==1))
    ROI.lesion(ROI.right.*ROI.lesion==1) = 0;
    ROI.contra(ROI.right.*ROI.lesion==1) = 0;
    ROI.contra(ROI.left.*ROI.contra==1) = 0;
elseif length(find(ROI.left.*ROI.lesion==1))<length(find(ROI.right.*ROI.lesion==1))
    ROI.lesion(ROI.left.*ROI.lesion==1) = 0;
    ROI.contra(ROI.left.*ROI.lesion==1) = 0;
    ROI.contra(ROI.right.*ROI.contra==1) = 0;
end

Z.data.masks.left = ROI.left;
Z.data.masks.right = ROI.right;
Z.data.masks.brain = ROI.brain;
Z.data.masks.CSF = ROI.CSF;
Z.data.masks.lesion = ROI.lesion;
Z.data.masks.contra = ROI.contra;

ROI_img = zeros(size(Z.data.masks.all));
ROI_img(Z.data.masks.left~=0) = 1;
ROI_img(Z.data.masks.right~=0) = 2;
ROI_img(Z.data.masks.CSF~=0) = 3;
ROI_img(Z.data.masks.contra~=0) = 5;
ROI_img(Z.data.masks.lesion~=0) = 4;


aedes_write_nifti(ROI_img,[output_path,'segmented_mask.nii']);
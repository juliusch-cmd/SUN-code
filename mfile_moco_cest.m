% #########################################
% Moco-tailored for CEST Z-spectra
% Input dimension is [X, Y, slice, offsets]
% Offset is from minus to positive
% Copyright by Phillip Sun
% #########################################
function mc_Ixyz_cestZ = mfile_moco_cest(Ixyz_cestZ_first,Ixyz_cestZ_raw,zfreq_ppm,ppm_moco_range,mode)
    [optimizer, metric] = imregconfig('monomodal');
    mslice = size(Ixyz_cestZ_first,3);

    if length(zfreq_ppm) > 15
        if length(ppm_moco_range) == 1
            [~, moco_ind_L] = min(abs(zfreq_ppm + abs(ppm_moco_range))); % Left offset for moco
            [~, moco_ind_R] = min(abs(zfreq_ppm - abs(ppm_moco_range))); % Right offset for moco
        else
            [~, moco_ind_L] = min(abs(zfreq_ppm + ppm_moco_range(1))); % Left offset for moco
            [~, moco_ind_R] = min(abs(zfreq_ppm - ppm_moco_range(2))); % Right offset for moco
        end       
        [moco_ind_L moco_ind_R]
        mc_Ixyz_cestZ = Ixyz_cestZ_raw;
        for slice = 1:mslice
            fixed_cest = mean(squeeze(Ixyz_cestZ_first(:,:,slice,:)),3); % Reference CEST                   
            for offset = 1:moco_ind_L+1
                tform_cest = imregtform(Ixyz_cestZ_raw(:,:,slice,offset),fixed_cest,mode,optimizer,metric); % 'rigid', 'translation'           
                mc_Ixyz_cestZ(:,:,slice,offset)=mfile_imwarp_ss(Ixyz_cestZ_raw(:,:,slice,offset),tform_cest,fixed_cest);
                % fixed_cest=squeeze(mc_Ixyz_cestZ(:,:,slice,offset));  % use of mean mocoed per RF power to be similar in intensity
            end
            for offset = 1 + moco_ind_R:length(zfreq_ppm)+1
                tform_cest = imregtform(Ixyz_cestZ_raw(:,:,slice,offset),fixed_cest,mode,optimizer,metric); % 'rigid'           
                mc_Ixyz_cestZ(:,:,slice,offset)=mfile_imwarp_ss(Ixyz_cestZ_raw(:,:,slice,offset),tform_cest,fixed_cest);
                % fixed_cest=squeeze(mc_Ixyz_cestZ(:,:,slice,offset));  % use of mean mocoed per RF power to be similar in intensity
            end
            if moco_ind_R > moco_ind_L
                % fixed_cest = mean(squeeze(mc_Ixyz_cestZ(:,:,slice,[moco_ind_L+1 moco_ind_R+1])),3);  % use of mean mocoed per RF power to be similar in intensity
                moco_cest = mean(squeeze(mc_Ixyz_cestZ(:,:,slice,moco_ind_L+1+1:moco_ind_R+1-1)),3);  % use of mean mocoed per RF power to be similar in intensity
                tform_cest = imregtform(moco_cest,fixed_cest,mode,optimizer,metric); % 'rigid'           
                for offset = moco_ind_L+1+1:moco_ind_R+1-1
                    mc_Ixyz_cestZ(:,:,slice,offset)=mfile_imwarp_ss(Ixyz_cestZ_raw(:,:,slice,offset),tform_cest,fixed_cest);
                end
            end
        end
    else
        mc_Ixyz_cestZ = Ixyz_cestZ_raw;
        for slice = 1:mslice
            fixed_cest = mean(squeeze(Ixyz_cestZ_first(:,:,slice,:)),3); % Reference CEST                   
            for offset = 1:length(zfreq_ppm)
                tform_cest = imregtform(Ixyz_cestZ_raw(:,:,slice,offset),fixed_cest,mode,optimizer,metric); % 'rigid', 'translation'           
                mc_Ixyz_cestZ(:,:,slice,offset)=mfile_imwarp_ss(Ixyz_cestZ_raw(:,:,slice,offset),tform_cest,fixed_cest);
            end
        end
    end
end
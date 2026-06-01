function [Z_map,Z_inv] = qCEST_util_Zdiff(Z_data,Z_offsets,o_lab,o_ref,mask)

[dx,dy,dz] = size(mask);
Z_map = zeros(dx,dy,dz);
Z_inv = zeros(dx,dy,dz);

for x = 1:dx
    for y = 1:dy
        for z = 1:dz
            if mask(x,y,z)~=0
                Z_ref = mean(interp1(Z_offsets,squeeze(Z_data(x,y,z,:)),o_ref));
                if isempty(o_lab)
                    Z_lab = 0;
                else
                    Z_lab = mean(interp1(Z_offsets,squeeze(Z_data(x,y,z,:)),o_lab));
                    Z_inv(x,y,z) = Z_lab.^(-1)-Z_ref.^(-1);
                end
                Z_map(x,y,z) = Z_ref-Z_lab;
                
            end
        end
    end
end
                
function z2 = qCEST_util_Zbase(z1)

z1 = qCEST_util_vec(z1);
peak_dip = min(z1(:));
z2 = z1-peak_dip.*ones(size(z1));
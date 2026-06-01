function [u2,v2] = qCEST_util_uniques(u1,v1)
u2 = unique(u1);
v2 = zeros(size(u2));
for n = 1:length(u2)
    v2(n) = mean(v1(find(u1==u2(n))));
end
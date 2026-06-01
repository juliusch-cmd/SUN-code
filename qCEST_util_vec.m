function v = qCEST_util_vec(u)
u = squeeze(u);
if size(u,2)==1
    v = u.';
else
    v = u;
end
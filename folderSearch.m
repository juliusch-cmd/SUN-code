function [List] = folderSearch(path) 

fles = dir(path);

lgth = length(fles);
List = [];
for x = 1:lgth
    if ~isempty(str2num(fles(x).name))
        if fles(x).isdir
            List{length(List)+1} = strcat(path,fles(x).name);
        end
    end
end
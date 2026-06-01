function [List] = A_SUNmod_Array_List(path)
% offsets are positive in increasing numerical order excluding zero

 dirList2 = folderSearch(path);
%  cd(dirList{1})
%  dirList2 = folderSearch(dirList{1});
 filenumber = length(dirList2);
 c = cell(filenumber,6);
 lgth = length(path);
 %%find all offsets and connect them with file folders
 
 for m = 1:filenumber
     m
     cd(dirList2{m})
     [hdr,msg] = ReadHeader2dseq1(strcat(dirList2{m},'/pdata/1/2dseq'));
     n = str2num(dirList2{m}(lgth+1:end));
     isfield(hdr,'method');
    if isfield(hdr,'method')
        [n, 'method'];
        c{n,7} = hdr.method.Method;
%          if strcmp(hdr.method.Method,'User:saturationFLASH_JJC')
        if isfield(hdr.method,'SUN_FreqOffset_List')
             [n, 'saturation'];
             % if strcmp(hdr.method.SL_CESTOnOff,'On')
                 c{n,2} = hdr.method.SUN_FreqOffset_List/(hdr.method.SUN_FreqOffset_List(1)/hdr.method.SUN_InitFreq);                 
                 c{n,3} = hdr.method.SUN_MTPower;
                 c{n,4} = hdr.method.SUN_MTDuration;
                 c{n,5} = hdr.method.PVM_NAverages;
                 % if isfield(hdr.method,'SL_LockAngle')
                 %    c{n,6} = hdr.method.SL_LockAngle;
                 % end
                 % 
                 % if isfield(hdr.method,'SL_SatMode')
                 %     c{n,8} = hdr.method.SL_SatMode;
                 % end
                 % c{n,9} = [hdr.method.SL_NBlock, hdr.method.SL_NPre, hdr.method.SL_NSat, hdr.method.SL_NPost];
                 % c{n,10} = hdr.method.PVM_DriftCompYesNo;
                 
             % else
             % 
             % 
             %     c{n,2} = '0';
             %     c{n,3} = '0';
             %     c{n,4} = '0';
             %     c{n,5} = '0';
             %     c{n,6} = '0';
             % end
             lgth = length(path);
            c{n,1} = dirList2{m}(lgth+1:end);
            if str2num(c{n,1})<100
                c{n,1} = strcat('0',c{n,1});
                if str2num(c{n,1})<10
                  c{n,1} = strcat('0',c{n,1});
                end
            end
        % elseif isfield(hdr.method,'Sat_PulseOnOff')
        %      [n, 'saturation'];
        %      if strcmp(hdr.method.Sat_PulseOnOff,'On')
        % 
        %          c{n,2} = hdr.method.Frequency_Offset/hdr.method.PVM_FrqRef(1);
        %          c{n,3} = hdr.method.Rabi_Frequency;
        %          c{n,4} = hdr.method.TSL;
        %          c{n,5} = hdr.method.SpinLockOnOff;
        %          c{n,6} = hdr.method.InitPul{3};
        %          c{n,9} = hdr.method.Method;
        %          if isfield(hdr.method,'Inv_PrepOnOff')
        %             c{n,7} = hdr.method.Inv_PrepOnOff;
        %          else
        %              c{n,7} = 'Off';
        %          end


            %  else
            % 
            % 
            %      c{n,2} = '0';
            %      c{n,3} = '0';
            %      c{n,4} = '0';
            %      c{n,5} = '0';
            %      c{n,6} = '0';
            %  end
            %  lgth = length(path);
            % c{n,1} = dirList2{m}(lgth+1:end);
            % if str2num(c{n,1})<100
            %     c{n,1} = strcat('0',c{n,1});
            %     if str2num(c{n,1})<10
            %       c{n,1} = strcat('0',c{n,1});
            %     end
            % end   
            
        else
             c{n,1} = 'none';
             c{n,2} = 'none';
             c{n,3} = 'none';
             c{n,4} = 'none';
         end
    else
        c{n,1} = 'none';
         c{n,2} = 'none';
         c{n,3} = 'none';
         c{n,4} = 'none';
    end
 end
 
 List = c;
 
 fclose('all');cd(path);
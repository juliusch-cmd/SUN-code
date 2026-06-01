function [Zspec_final,offsets,ss,rsq]=qCEST_qfcn_iterate_no(Zspec,start,freq,acq,interp_opts,fit_model,bnds)

% paramss = zeros(length(start),3);
% paramss(:,1) = start;
% weight = 10*ones(length(start),1);
% weight(1:3:end) = 100;
% h = waitbar(0,'Iterative Fit...');

% figure;hold on;
% plot(freq.freq,Zspec)

% for n = 1:2
%     start1 = paramss(:,n);
zfit = qCEST_util_bounds(start,acq,1.5,fit_model,bnds);
[Zspec_final,offsets,ss,rsq]=qCEST_fitlib_Zfit(freq, Zspec, zfit,interp_opts,acq);
%     paramss(:,n+1) = ss;
%     % plot(offsets.freq,Zspec_final.Zspec_fit)
% end

% count = 3;
% 
% 
% while sum(weight.*abs(abs(paramss(:,3)-paramss(:,2))-abs(paramss(:,2)-paramss(:,1))))>0.1&&count<1000
%     start1 = paramss(:,3);
%     zfit = qCEST_util_bounds(start1,acq,1.1,fit_model,bnds);
%     [Zspec_final,offsets,ss,rsq]=qCEST_fitlib_Zfit(freq, Zspec, zfit,interp_opts,acq);
%     % plot(offsets.freq,Zspec_final.Zspec_fit)
%     paramss(:,n+1) = ss;
%     paramss(:,1:2) = paramss(:,2:3);
%     paramss(:,3) = ss;
%     count = count+1;
%     waitbar(count/1000,h,['Iterative Fit ',num2str(round(count/100)),'% completed...']);
%     drawnow;
% end
% close(h)
% 
% if sum(weight.*abs(abs(paramss(:,3)-paramss(:,2))))>1
%     flag=1;
% elseif sum(weight.*abs(abs(paramss(:,3)-paramss(:,2))-abs(paramss(:,2)-paramss(:,1))))>0.1
%     flag = 2;
% else
%     flag = 0;
% end

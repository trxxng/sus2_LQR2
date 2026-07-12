function fit = fitness(xval)

%fit = sus_cl_LQR_f(xval);
[fit,RTF1,u1,ts] = sus_cl_LQR_f(xval);
%if ((RTF1>1)||(SD1>0.01)||(u1>50))
if ((RTF1>1)||(u1>50))||(ts>1.5)
    fit = Inf;
end

% if ((RTF1>1)||(u1>30)||(umax>915))
% %if umax>915
%     fit = Inf;
% end
end

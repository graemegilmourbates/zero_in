function [root,info] = modifiedzeroin3040557406(func, Int, params)
    a=Int.a; b=Int.b;
    TOL=params.func_tol;

    % check if 0 is a solution
    % a bit silly, but only one additional evaluation for trivial solution.
    if(func(0)==0)
        root=0; info.flag=1; return;
    end

    % initial values
    x0=a; x1=(a+b)/2; x2=b;
    f0=func(x0); f1=func(x1); f2=func(x2);
    tmp=f0;

    % store values for iqi fails, reduce uneeded function evals.
    fa=f0; fb=f2; fmid=f1;

    while abs(b-a) > params.root_tol
        % check if any value is a root
        if abs(f0) < TOL
            root = x0; info.flag=1; return;
        elseif abs(f1) < TOL
            root = x1; info.flag=1; return;
        elseif abs(f2) < TOL
            root = x2; info.flag=1; return;
        end
    
        % check interval Length
        if (abs(b-a)<params.root_tol)
            root=0; info.flag=0; return;
        end
    
        % check for duplicate function values and use bisection
        if f0 == f1 || f0 == f2 || f1 == f2
            % Bisect
            if(f0*f1>0)
                a=x1; b=x2;
                f0=f1; 
                x1=(a+b)/2; f1=func(x1);
            else
                a=x0; b=x1;
                f2=f1;
                x1=(a+b)/2; f1=func(x1);
            end
            % update iqi fail values
            fa=f0; fb=f2; fmid=f1;
        end
    
        % save previous function value
        prev=f2;
        i=0;
        iqi_success=true;

        % do IQI max four times
        while(i<4 && iqi_success)
            % inverse quadratic interpolation (IQI)
            L0 = (f1*f2)/((f0-f1)*(f0-f2));
            L1 = (f0*f2)/((f1-f0)*(f1-f2));
            L2 = (f0*f1)/((f2-f0)*(f2-f1));
            x3 = L0*x0+L1*x1+L2*x2;
    
            % check if IQI is valid ie in bounds
            if(x3 < a || x3 > b || isnan(x3) || isinf(x3))
                % bisect if IQI failed
                iqi_success=false;
                break;
            end
    
            % if IQI is in bounds continue
            if(f0*f2<0)
                x1=x2; x2=x3;
                f1=f2; f2=func(x3);
            else
                x0=x1; x1=x2; x2=x3;
                f0=f1; f1=f2; f2=func(x3);
            end
            i=i+1;
        end

        if iqi_success
            % if IQI found root
            if(abs(f2)<TOL)
                root=x3; info.flag=1; return;
            end
    
            % if IQI is reduced by factor of 2.
            if(abs(f2)<abs(prev/2))
                % check if any roots found
                if abs(f2) < TOL
                    root = x3; info.flag=1; return;
                % recursive Call, check if IQI replaces a or b
                elseif tmp * f2 < 0
                    if(abs(x3-a)<params.root_tol)
                        root = x3; info.flag=1; return;
                    end
                    b=x3;
                    x0 = a; f0 = fa;
                    x1 = (a+b)/2; f1 = func(x1);
                    x2 = b;
                else
                    if(abs(x3-b)<params.root_tol)
                        root = x3; info.flag=1; return;
                    end
                    a=x3;
                    x0 = a; f0 = f2;
                    tmp=f0;
                    f2=fb;
                    x1 = (a+b)/2; f1 = func(x1);
                    x2 = b;
                end
        
            % IQI did not reduce by factor of 2 bisect.
            else
                if(f0*f1>0)
                    a=x1; b=x2;
                    f0=f1; 
                    x1=(a+b)/2; f1=func(x1);
                else
                    a=x0; b=x1;
                    f2=f1;
                    x1=(a+b)/2; f1=func(x1);
                end
            end

        else
            % bisection here for iqi fail:
            % use iqi fail stored values for reduced evals
            x0 = a; f0 = fa;
            x1 = (a+b)/2; f1 = fmid;
            x2 = b; f2 = fb;
            if(f0*f1>0)
                a=x1; b=x2;
                f0=f1; 
            else
                a=x0; b=x1;
                f2=f1;
            end
        end
    end
    root=(a+b)/2;
    info.flag=0;
end

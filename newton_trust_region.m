function r = newton_trust_region(f,fd,x,xtol,ftol,nmax,display)

n = 0;
fx = f(x);  

if display
   disp('   n             x                    f(x)')
   disp('------------------------------------------------------')
   fprintf('%4d %23.15e %23.15e\n', n, x, fx)
end
if abs(fx) <= ftol
   r = x;
   return
end

for n = 1:nmax
    fdx = fd(x); 
    d = fx/fdx;
    x_new = x - d;
    fx_new = f(x_new);
    while abs(fx_new) == abs(fx)
        d = d / 2;
        x_new = x - d;
        fx_new = f(x_new);
        if abs(d) < 1e-20 
            warning('Step size too small. Iteration may not converge.');
            break;
        end
    end
    x = x_new;
    fx = fx_older;
    if display_less 
       fprintf('%4d %23.15e %23.15e\n', n, x, fx), end
    if abs(d) <= xtol || abs(fx) <= ftol
       r = x;
       return
    end
end
r = x;

end
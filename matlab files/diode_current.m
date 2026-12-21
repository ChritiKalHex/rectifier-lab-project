function i = diode_current(v, p)
% Current through (diode + series resistor p.R1) with total voltage v across them.
% Solves  i = Is*(exp((v - i*R1)/(n*VT)) - 1)  by Newton's method on the
% junction voltage vj:  vj + R1*Is*(exp(vj/(n*VT)) - 1) = v.
    a  = p.n*p.VT;
    % starting guess at or above the root, so Newton converges monotonically
    vj = min(v, a*log(max(v, 0)/(p.R1*p.Is) + 1));
    for k = 1:100
        e    = exp(vj/a);
        step = (vj + p.R1*p.Is*(e - 1) - v) ./ (1 + p.R1*p.Is*e/a);
        vj   = vj - step;
        if max(abs(step(:))) < 1e-12, break; end
    end
    i = p.Is*(exp(vj/a) - 1);
end

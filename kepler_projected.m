function [t,y] = kepler_projected(y0, tspan, mu, h)
    % y = [q; p], q,p ∈ R^2
    N = ceil((tspan(2)-tspan(1))/h);
    t = linspace(tspan(1),tspan(2),N)';
    y = zeros(4,N);
    y(:,1) = y0;
    E0 = 0.5*dot(y0(3:4),y0(3:4)) - mu / norm(y0(1:2));
    L0 = cross([y0(1:2);0], [y0(3:4);0]);
    for n=1:N-1
        yn = y(:,n);
        k1 = f(yn,mu);
        k2 = f(yn+0.5*h*k1,mu);
        k3 = f(yn+0.5*h*k2,mu);
        k4 = f(yn+h*k3,mu);
        y_tilde = yn + h*(k1+2*k2+2*k3+k4)/6;
        % projection: solve λ adjustments to restore invariants
        q = y_tilde(1:2); p = y_tilde(3:4);
        gradE_q = mu * q / norm(q)^3;
        gradE_p = p;
        gradL_q = null; gradL_p = null; % in 2D L is scalar
        W = [gradE_q', gradE_p'; gradL_q', gradL_p'];
        delta = W' \ ([E0; L0] - [0.5*dot(p,p)-mu/norm(q); cross([q;0],[p;0])(3)]);
        y(:,n+1) = y_tilde + [delta(1)*gradE_q + delta(2)*gradL_q;
                              delta(1)*gradE_p + delta(2)*gradL_p];
    end
end

function dy = f(y,mu)
    q = y(1:2); p = y(3:4);
    normq = norm(q);
    dq = p;
    dp = -mu * q / normq^3;
    dy = [dq; dp];
end

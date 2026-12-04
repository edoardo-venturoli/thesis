% Hamiltoniana H(q,p) = 0.5*p^2 - 1/|q| in 2D
function energy_plot_projection
    h = 0.05;
    T = 500;
    N = round(T/h);
    t = (0:N)*h;
    
    % Inizializzazione
    q0 = [1; 0]; p0 = [0; 0.9];
    y0 = [q0; p0];
    
    methods = {@rk4, @rk4_proj, @rk4_symproj, @rk4_symplproj};
    labels = {'(a) no projection', '(b) projection', ...
              '(c) symmetric projection', '(d) symplectic projection'};
    colors = lines(4);
    
    figure; hold on;
    for k = 1:4
        y = y0;
        E = zeros(1, N+1);
        E(1) = H(y);
        for n = 1:N
            y = methods{k}(y, h);
            E(n+1) = H(y);
        end
        plot(t, E - E(1), 'DisplayName', labels{k}, 'Color', colors(k,:));
    end
    xlabel('Time');
    ylabel('Energy error');
    legend show;
    title('Figure 4.3 – Energy error for different projection methods');
end

function y = rk4(y, h)
    k1 = f(y);
    k2 = f(y + 0.5*h*k1);
    k3 = f(y + 0.5*h*k2);
    k4 = f(y + h*k3);
    y = y + h/6 * (k1 + 2*k2 + 2*k3 + k4);
end

function y = rk4_proj(y, h)
    y = rk4(y, h);
    y = project_energy(y, H(y));
end

function y = rk4_symproj(y, h)
    y = rk4(y, h/2);
    y = project_energy(y, H(y));
    y = rk4(y, h/2);
end

function y = rk4_symplproj(y, h)
    y = rk4(y, h);
    % Applica proiezione symplettica lineare (semplificata)
    y = y - gradH(y) * ((H(y)-H0)/norm(gradH(y))^2);
end

function dy = f(y)
    q = y(1:2); p = y(3:4);
    dq = p;
    dp = -q / norm(q)^3;
    dy = [dq; dp];
end

function val = H(y)
    q = y(1:2); p = y(3:4);
    val = 0.5 * dot(p,p) - 1 / norm(q);
end

function grad = gradH(y)
    q = y(1:2); p = y(3:4);
    grad_q = q / norm(q)^3;
    grad_p = p;
    grad = [grad_q; grad_p];
end

function y_proj = project_energy(y, E_target)
    % Gradiente dell'Hamiltoniana
    grad = gradH(y);
    % Proiezione sulla varietà H = cost
    delta = (H(y) - E_target) / (norm(grad)^2 + 1e-12);
    y_proj = y - delta * grad;
end

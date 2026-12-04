clear all
close all
clc
% --- Esempio 2: Sistema Solare Esterno ---

% Parametri
G = 4*pi^2; % costante gravitazionale in unità astronomiche (AU, anni)
m_sun = 1;
% Pianeti esterni: Giove, Saturno, Urano, Nettuno
% Dati da Hairer et al. (semplificati)
planets = {
    'Giove',   0.0009543, 5.2, 0;
    'Saturno', 0.0002857, 9.54, 0;
    'Urano',   0.0000437, 19.19, 0;
    'Nettuno', 0.0000515, 30.06, 0;
};

num_planets = size(planets,1);
h = 0.03;
t = 200;
N = floor(t/h);

% Stato: posizione e velocità in 2D (x,y)
q = zeros(2,num_planets,N+1);
p = zeros(2,num_planets,N+1);

% Inizializzazione (posizione lungo x, velocità lungo y)
for i=1:num_planets
    r = planets{i,3};
    q(:,i,1) = [r; 0];
    % velocità circolare v = sqrt(G*M_sun/r)
    v = sqrt(G*m_sun / r);
    p(:,i,1) = [0; v] * planets{i,2}; % momento = massa * velocità
end

% Funzione accelerazione pianeta i dovuta a sole (ignoro interazioni planetarie)
accel = @(q_i) -G * m_sun * q_i / norm(q_i)^3;

for n=1:N
    for i=1:num_planets
        %switch method
            %case 1 % Eulero esplicito
                q(:,i,n+1) = q(:,i,n) + h * p(:,i,n)/planets{i,2}; % v = p/m
                p(:,i,n+1) = p(:,i,n) + h * planets{i,2} * accel(q(:,i,n));
            % case 2 % Eulero simplettico
            %     p(:,i,n+1) = p(:,i,n) + h * planets{i,2} * accel(q(:,i,n));
            %     q(:,i,n+1) = q(:,i,n) + h * p(:,i,n+1)/planets{i,2};
        %end
    end
end

% Plot orbite pianeti
figure(3)
hold on
colors = lines(num_planets);
for i=1:num_planets
    plot(squeeze(q(1,i,:)), squeeze(q(2,i,:)), 'Color', colors(i,:), 'LineWidth', 1.5)
end
plot(0,0,'yo','MarkerSize',10,'MarkerFaceColor','y') % Sole
axis equal
grid on
title(['Sistema Solare Esterno, metodo = Eulero esplicito'])
xlabel('x [AU]')
ylabel('y [AU]')
legend(planets(:,1))

% Energia totale sistema (solo energia cin + pot)
energy_sys = zeros(1,N+1);
for n=1:N+1
    kin = 0; pot = 0;
    for i=1:num_planets
        kin = kin + 0.5 * planets{i,2} * norm(p(:,i,n)/planets{i,2})^2;
        pot = pot - G * m_sun * planets{i,2} / norm(q(:,i,n));
    end
    energy_sys(n) = kin + pot;
end

figure(4)
plot(0:h:t, energy_sys - energy_sys(1), 'k')
grid on
title('Errore Energia Sistema Solare Esterno')
xlabel('Tempo [anni]')
ylabel('Delta Energia')


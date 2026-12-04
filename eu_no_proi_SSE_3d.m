clear all
close all
clc

% Costanti
G = 4*pi^2; % AU^3 / (anno^2 * M☉)
m_sun = 1;

% Pianeti con dati da Tabella 2.2 (Nome, massa, semiasse, eccentricità, inclinazione [°])
planets = {
    'Giove',   0.0009543, 5.2026, 0.0489, 1.304;
    'Saturno', 0.0002857, 9.5549, 0.0565, 2.485;
    'Urano',   0.0000437, 19.2184, 0.0464, 0.773;
    'Nettuno', 0.0000515, 30.1104, 0.0097, 1.770;
};

disp(planets)

num_planets = size(planets,1);

h = 0.03;       % passo temporale 
t_end = 2000;    % tempo finale 
N = floor(t_end / h);

% Preallocazione array stati: posizione e quantità di moto (3D)
q = zeros(3, num_planets, N+1);
p = zeros(3, num_planets, N+1);

% Fattore di scala z (per ingrandire le inclinazioni)
z_scale = 5;

% Inizializzazione posizioni e quantità di moto con eccentricità e inclinazione
for i = 1:num_planets
    m = planets{i,2};
    a = planets{i,3};
    e = planets{i,4};
    inc_deg = planets{i,5};
    inc_rad = deg2rad(inc_deg);

    % Velocità iniziale tangenziale al perielio
    v = sqrt(G * m_sun * (1 - e) / (a * (1 + e)));

    % Posizione iniziale al perielio lungo x
    q0 = [a*(1 - e); 0; 0];

    % Matrice rotazione attorno all'asse x per inclinazione orbitale
    Rx = [1, 0, 0;
          0, cos(inc_rad), -sin(inc_rad);
          0, sin(inc_rad),  cos(inc_rad)];

    % Posizione iniziale inclinata
    q(:,i,1) = Rx * q0;

    % Velocità iniziale ortogonale alla posizione (asse y), inclinata
    v0 = [0; v; 0];
    p(:,i,1) = m * (Rx * v0); % quantità di moto
end

% Funzione accelerazione pianeta i dovuta al Sole (ignoro interazioni planetarie)
accel = @(q_i) -G * m_sun * q_i / norm(q_i)^3;

% Integrazione con Eulero esplicito
for n = 1:N
    for i = 1:num_planets
        m = planets{i,2};

        % Aggiorno posizione e quantità di moto
        q(:,i,n+1) = q(:,i,n) + h * (p(:,i,n) / m); % v = p/m
        p(:,i,n+1) = p(:,i,n) + h * m * accel(q(:,i,n));
    end
end

% Applico la scala su z
q(3,:,:) = z_scale * q(3,:,:);

% Plot orbite 3D statiche (con scala z)
figure(1)
hold on
colors = lines(num_planets);
for i = 1:num_planets
    plot3(squeeze(q(1,i,:)), squeeze(q(2,i,:)), squeeze(q(3,i,:)), 'Color', colors(i,:), 'LineWidth', 1.5);
end
plot3(0, 0, 0, 'yo', 'MarkerSize', 12, 'MarkerFaceColor', 'y'); % Sole
axis equal
grid on
view(3)
xlabel('x [AU]')
ylabel('y [AU]')
zlabel('z [AU] (scala x5)')
title('Sistema Solare Esterno 3D - Eulero esplicito con scala z')
legend(planets(:,1), 'Location', 'best')

% --- Animazione ---
figure(2)
hold on
plot3(0,0,0,'yo','MarkerFaceColor','y','MarkerSize',12) % Sole
axis equal
grid on
view(3)
xlabel('x [AU]')
ylabel('y [AU]')
zlabel('z [AU] (scala x5)')
title('Animazione Sistema Solare Esterno')
legend(planets(:,1), 'Location', 'best')

% Plot orbite per riferimento nell'animazione (opzionale, più lento)
for i = 1:num_planets
    plot3(squeeze(q(1,i,:)), squeeze(q(2,i,:)), squeeze(q(3,i,:)), '-', 'Color', colors(i,:));
end

% Inizializzo i puntini dei pianeti
h_planets = gobjects(num_planets,1);
for i = 1:num_planets
    h_planets(i) = plot3(q(1,i,1), q(2,i,1), q(3,i,1), 'o', 'Color', colors(i,:), 'MarkerSize', 8, 'MarkerFaceColor', colors(i,:));
end

% Loop animazione (ogni 50 passi per velocizzare)
step_anim = 50;
for n = 1:step_anim:N+1
    for i = 1:num_planets
        set(h_planets(i), 'XData', q(1,i,n), 'YData', q(2,i,n), 'ZData', q(3,i,n));
    end
    drawnow
end

clear all
close all
clc

% Costanti
G = 2.95912208286*10^(-4);
m_sole = 1.00000597682;

% Pianeti: nome, massa
pianeti = {
	'Giove',   0.000954786104043;
    'Saturno', 0.000285583733151;
    'Urano',   0.0000437273164546;
    'Nettuno', 0.0000517759138449;
	'Plutone', 1/(1.3*10^8);
};

disp(pianeti)

num_pianeti = size(pianeti,1);

h = 1;	% passo per Eulero esplicito

t_fine = 200000; 
N = floor(t_fine / h);

% Preallocazione array stati: posizione e quantità di moto (3D)
q = zeros(3, num_pianeti, N+1);
p = zeros(3, num_pianeti, N+1);

% Inizializzazione q e p (ricordo p = m*v)
% Giove
q(:,1,1) = [-3.5023653; -3.8169847; -1.5507963];
p(:,1,1) = pianeti{1,2}*[0.00565429; -0.00412490; -0.00190589];
% Saturno
q(:,2,1) = [9.0755314; -3.0458353; -1.6483708];
p(:,2,1) = pianeti{2,2}*[0.00168318; 0.00483525; 0.00192462];
% Urano
q(:,3,1) = [8.3101420; -16.2901086; -7.2521278];
p(:,3,1) = pianeti{3,2}*[0.00354178; 0.00137102; 0.00055029];
% Nettuno
q(:,4,1) = [11.4707666; -25.7294829; -10.8169456];
p(:,4,1) = pianeti{4,2}*[0.00288930; 0.00114527; 0.00039677];
% Plutone
q(:,5,1) = [-15.5387357; -25.2225594; -3.1902382];
p(:,5,1) = pianeti{5,2}*[0.00276725; -0.00170702; -0.00136504];

H0 = zeros(1,num_pianeti);
L0 = zeros(3,num_pianeti);
for i = 1:num_pianeti
    m = pianeti{i,2};
    v = p(:,i,1) / m;
    H0(i) = 0.5 * m * norm(v)^2 - G * m_sole * m / norm(q(:,i,1));
	L0(:,i) = cross(q(:,i,1),p(:,i,1));
end


% Funzione accelerazione pianeta i dovuta al Sole (ignoro interazioni planetarie)
accel = @(q_i) -G * m_sole * q_i / norm(q_i)^3;

% Integrazione con Eulero esplicito
for n = 1:N
    for i = 1:num_pianeti
        m = pianeti{i,2};

        % Aggiorno posizione e quantità di moto
        q(:,i,n+1) = q(:,i,n) + h * (p(:,i,n) / m); % v = p/m
        p(:,i,n+1) = p(:,i,n) + h * m * accel(q(:,i,n));

		% Proiezione sull'energia iniziale H0 (correzione)
		q_corr = q(:,i,n+1);
		p_corr = p(:,i,n+1);

		% Valore attuale di H e di L
		v = p_corr / m;
		H = 0.5 * m * norm(v)^2 - G * m_sole * m / norm(q_corr);
		L = cross(q_corr,p_corr);

		% Gradiente della Hamiltoniana
		grad_Hq = G * m_sole * m * q_corr / norm(q_corr)^3;
		grad_Hp = v;
		gradH = [grad_Hp; grad_Hq]'; % 6x1

		% Gradiente momento angolare
		q1 = q_corr(1); q2 = q_corr(2); q3 = q_corr(3);
		p1 = p_corr(1); p2 = p_corr(2); p3 = p_corr(3);

		Sq = [0 -q3 q2; 
			  q3 0 -q1; 
			  -q2 q1 0];
		Sp = [0 -p3 p2; 
			  p3 0 -p1; 
			  -p2 p1 0];

		grad_L = [-Sp; Sq]; % 6x3

		% Calcolo scostamenti
		RH = H - H0(i);
		RL = L - L0(:,i);
		R = -[RH; RL];		   % 4x1
		
		mat = [gradH; grad_L'];  % 6x4
		A = mat*mat' + 10^(-6.83)*eye(4);		   % 4x4
		lambda = A\R;
	
		% Aggiorno
		dz = mat' * lambda;    % 6x1
        p(:,i,n+1) = p_corr + dz(1:3);
        q(:,i,n+1) = q_corr + dz(4:6);
    end
end

% Plot orbite 3D statiche
figure(1)
hold on
colors = lines(num_pianeti);
for i = 1:num_pianeti
    plot3(squeeze(q(1,i,:)), squeeze(q(2,i,:)), squeeze(q(3,i,:)), 'Color', colors(i,:), 'LineWidth', 1.5);
end
plot3(0, 0, 0, 'yo', 'MarkerSize', 12, 'MarkerFaceColor', 'y'); % Sole
axis equal
grid on
view(3)
xlabel('x [AU]')
ylabel('y [AU]')
zlabel('z [AU]')
title('Sistema Solare Esterno 3D - Eulero esplicito')
legend(pianeti(:,1), 'Location', 'best')

% --- Animazione ---
v = VideoWriter('SSE_eul_espl_proi_H.mp4','MPEG-4');
open(v);
figure(2)
hold on
plot3(0,0,0,'yo','MarkerFaceColor','y','MarkerSize',12) % Sole
axis equal
grid on
view(3)
xlabel('x [AU]')
ylabel('y [AU]')
zlabel('z [AU]')
title('Animazione Sistema Solare Esterno - Eulero Esplicito')

% Plot orbite per riferimento nell'animazione (opzionale, più lento)
for i = 1:num_pianeti
    plot3(squeeze(q(1,i,:)), squeeze(q(2,i,:)), squeeze(q(3,i,:)), '-', 'Color', colors(i,:));
end

% Inizializzo i puntini dei pianeti
h_planets = gobjects(num_pianeti,1);
for i = 1:num_pianeti
    h_planets(i) = plot3(q(1,i,1), q(2,i,1), q(3,i,1), 'o', 'Color', colors(i,:), 'MarkerSize', 8, 'MarkerFaceColor', colors(i,:), 'DisplayName', pianeti{i,1});
end

legend(h_planets, 'Location', 'Best')


% Loop animazione (ogni 25 passi per velocizzare)
step_anim = 25;
for n = 1:step_anim:N+1
    for i = 1:num_pianeti
        set(h_planets(i), 'XData', q(1,i,n), 'YData', q(2,i,n), 'ZData', q(3,i,n));
    end
    drawnow
	frame = getframe(gcf);
    
    % Scrivo il frame nel video
    writeVideo(v,frame);
end
close(v);

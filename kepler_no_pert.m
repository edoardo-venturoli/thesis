% Calcola la soluzione del problema Kepleriano con i metodi di Eulero
% esplicito ed Eulero simplettico:
%	(1) senza proiezioni
%	(2) con proiezione su H
%	(3) con proiezione su H ed L
% dove H è l'Hamiltoniana perturbata (pag. 111) definita nella funzione 
% 'hamiltoniana_kepler.m' ed L è il momento angolare definito nella
% funzione 'ang_mom_kepler.m'

clear all
close all
clc

% -------------------------------------------------------------------------
%						DATI INIZIALI
% -------------------------------------------------------------------------
e = 0.6;			% eccentricità
t = 200; h = 0.0005;% per eulero esplicito
% t = 200; h = 0.05;	% per eulero simplettico
N = floor(t/h);
q = zeros(2, N+1); 
p = zeros(2, N+1); 
q(:,1) = [1-e; 0];
p(:,1) = [0; sqrt((1+e)/(1-e))];

% -------------------------------------------------------------------------
%					H ed L ai valori iniziali
% -------------------------------------------------------------------------
H0 = hamiltoniana_kepler_no_pert(p(:,1),q(:,1));
L0 = ang_mom_kepler(p(:,1),q(:,1));

% -------------------------------------------------------------------------
%						EULERO ESPLICITO NO PROIEZIONE
% -------------------------------------------------------------------------
for n = 1:N
    r2 = q(1,n)^2 + q(2,n)^2;
    r = sqrt(r2);
    coeff = (1 / r^3);
    % Derivata del potenziale
    gradV = coeff * q(:,n);
    % Aggiornamento con Eulero esplicito
    q(:,n+1) = q(:,n) + h * p(:,n);
    p(:,n+1) = p(:,n) - h * gradV;
end

% Plot orbita
figure(1);
plot(q(1,:), q(2,:), 'b-', 'LineWidth', 1.5);
axis equal; grid on;
title('Eulero esplicito - Traiettoria');
xlabel('q_1'); ylabel('q_2');

% Errori
for n = 1:N+1
    Hvals(n) = hamiltoniana_kepler_no_pert(p(:,n), q(:,n));
    Lvals(n) = ang_mom_kepler(p(:,n), q(:,n));
end

figure(2);
plot((0:N)*h, abs(Hvals - H0)); title('Errore energia - Eulero esplicito');



% -------------------------------------------------------------------------
%						EULERO SIMPLETTICO NO PROIEZIONE
% -------------------------------------------------------------------------
% for n = 1:N
%     r2 = q(1,n)^2 + q(2,n)^2;
%     r = sqrt(r2);
%     coeff = (1 / r^3);
%     gradV = coeff * q(:,n);
%     % 1. Aggiorno prima p
%     p(:,n+1) = p(:,n) - h * gradV;
%     % 2. Poi aggiorno q con p nuovo
%     q(:,n+1) = q(:,n) + h * p(:,n+1);
% end
% 
% % Plot orbita
% figure(1);
% plot(q(1,:), q(2,:), 'r-', 'LineWidth', 1.5);
% axis equal; grid on;
% title('Eulero simplettico - Traiettoria');
% xlabel('q_1'); ylabel('q_2');
% 
% % Errori
% for n = 1:N+1
%     Hvals(n) = hamiltoniana_kepler_no_pert(p(:,n), q(:,n));
%     Lvals(n) = ang_mom_kepler(p(:,n), q(:,n));
% end
% 
% figure(2);
% plot((0:N)*h, abs(Hvals - H0)); title('Errore energia - Eulero simplettico');


% % Plot orbita
% figure(2);
% plot(q(1,:), q(2,:), 'b-'); % traiettoria
% hold on;
% hDot = plot(q(1,1), q(2,1), 'ro', 'MarkerSize',8, 'MarkerFaceColor','r'); % puntino iniziale
% axis equal;
% grid on;
% xlabel('q_1'); ylabel('q_2');
% title('Eulero simplettico - Traiettoria');
% 
% for k = 1:size(q,2)
%     set(hDot, 'XData', q(1,k), 'YData', q(2,k)); % aggiorna posizione puntino
%     drawnow;
%     pause(0.01); % pausa per rendere visibile il movimento, regola se vuoi
% end
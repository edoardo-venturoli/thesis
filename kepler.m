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
% t = 200;			% intervallo di tempo eulero esplicito
 t = 316;			% intervallo di tempo eulero simplettico
 h = 0.03;			% passo per eulero esplicito no proiezione, proiezione su H ed eulero simplettico
% t = 1700; h = 0.02; % tempo e passo per eulero esplicito con proiezione su H ed L
N = floor(t/h);
q = zeros(2, N+1); 
p = zeros(2, N+1); 
q(:,1) = [1-e; 0];
p(:,1) = [0; sqrt((1+e)/(1-e))];

% -------------------------------------------------------------------------
%					H ed L ai valori iniziali
% -------------------------------------------------------------------------
H0 = hamiltoniana_kepler(p(:,1),q(:,1));
L0 = ang_mom_kepler(p(:,1),q(:,1));

% -------------------------------------------------------------------------
%						EULERO ESPLICITO NO PROIEZIONE
% -------------------------------------------------------------------------
% for n = 1:N
%     r2 = q(1,n)^2 + q(2,n)^2;
%     r = sqrt(r2);
%     coeff = (1 / r^3) + (0.0075 / r^5);
% 
%     % Derivata del potenziale
%     gradV = coeff * q(:,n);
% 
%     % Aggiornamento con Eulero esplicito
%     q(:,n+1) = q(:,n) + h * p(:,n);
%     p(:,n+1) = p(:,n) - h * gradV;
% end
% 
% % Plot orbita
% figure(1);
% plot(q(1,:), q(2,:), 'b-', 'LineWidth', 1.5);
% axis equal; grid on;
% title('Eulero esplicito - Traiettoria');
% xlabel('q_1'); ylabel('q_2');

% % Errori
% for n = 1:N+1
%     Hvals(n) = hamiltoniana_kepler(p(:,n), q(:,n));
%     Lvals(n) = ang_mom_kepler(p(:,n), q(:,n));
% end
% 
% figure(2);
% subplot(2,1,1); plot((0:N)*h, abs(Hvals - H0)); title('Errore energia');
% subplot(2,1,2); plot((0:N)*h, abs(Lvals - L0)); title('Errore momento angolare');


% -------------------------------------------------------------------------
%						EULERO SIMPLETTICO NO PROIEZIONE
% % -------------------------------------------------------------------------
% for n = 1:N
%     r2 = q(1,n)^2 + q(2,n)^2;
%     r = sqrt(r2);
%     coeff = (1 / r^3) + (0.0075 / r^5);
%     gradV = coeff * q(:,n);
% 
%     % 1. Aggiorno p prima
%     p(:,n+1) = p(:,n) - h * gradV;
% 
%     % 2. Poi aggiorno q con p nuovo
%     q(:,n+1) = q(:,n) + h * p(:,n+1);
% end
% 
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
%  for k = 1:size(q,2)
%      set(hDot, 'XData', q(1,k), 'YData', q(2,k)); % aggiorna posizione puntino
%      drawnow;
%      pause(0.01); % pausa per rendere visibile il movimento, regola se vuoi
%  end

% -------------------------------------------------------------------------
%					EULERO ESPLICITO CON PROIEZIONE SU H
% -------------------------------------------------------------------------
% for n = 1:N
%     r2 = sum(q(:,n).^2);
%     r = sqrt(r2);
%     coeff = (1 / r^3) + (0.0075 / r^5);
%     gradV = coeff * q(:,n);
% 
% %   Eulero esplicito
%     q_temp = q(:,n) + h * p(:,n);
%     p_temp = p(:,n) - h * gradV;
% 
% %   Proiezione: definizione del gradiente H
%     gradH_q = ((1 / r^3) + (0.0075 / r^5)) * q(:,n);
%     gradH_p = p(:,n);
% 
%     gradH = [gradH_p; gradH_q];
%     state_temp = [p_temp; q_temp];
% 
% %	Funzione per correzione
%     H_temp = hamiltoniana_kepler(p_temp,q_temp);
%     deltaH = H_temp - H0;
% 
%     norm_sq = norm(gradH)^2;
%     lambda = -deltaH / norm_sq;
% 
%     correction = lambda * gradH;
% 
%  %  Correzione (p, q)
%     p(:,n+1) = p_temp + correction(1:2);
%     q(:,n+1) = q_temp + correction(3:4);
% end
% 
% % plot orbita
% figure(3);
% plot(q(1,:), q(2,:), 'b-', 'LineWidth', 1.5);
% axis equal; grid on;
% title('Eulero esplicito con proiezione su H - Traiettoria');
% xlabel('q_1'); ylabel('q_2');
% 
% % -------------------------------------------------------------------------
% %					EULERO ESPLICITO CON PROIEZIONE SU H ED L
% % -------------------------------------------------------------------------
% p_temp = p(:,1);
% for n = 1 : N
% 	% ------------- EULERO ESPLICITO ------------------
% 	r2 = q(1,n)^2 + q(2,n)^2;
% 	r = sqrt(r2);
% 	coeff = (1 / r^3) + (0.0075 / r^5);
% 
% 	% Derivata del potenziale
% 	gradV = coeff * q(:,n);
% 
% 	% Aggiornamento con Eulero esplicito
% 	q_temp = q(:,n) + h * p_temp;
% 	p_temp = p_temp - h * gradV;
% 
% 	% ------------- PROIEZIONE -----------------------
% 	% Calcolo scostamenti
% 	RH = hamiltoniana_kepler(p_temp,q_temp) - H0;
% 	RL = ang_mom_kepler(p_temp,q_temp) - L0;
% 
% 	R = -[RH; RL];
% 
% 	% Devo risolvere il sistema [grad H^T grad H, grad H^T grad L; grad L^T grad H, grad L^T grad L] lambda = -[RH; RL]
% 	gradH_p = p_temp;
% 	gradH_q = ((1 / r^3) + (0.0075 / r^5)) * q_temp;
% 	gradH = [gradH_p; gradH_q];
% 
% 	gradL_p = [-q_temp(2); q_temp(1)];
% 	gradL_q = [p_temp(2); -p_temp(1)];
% 	gradL = [gradL_p; gradL_q];
% 
% 	A(1,1) = gradH' * gradH;
% 	A(1,2) = gradH' * gradL;
% 	A(2,1) = gradL' * gradH;
% 	A(2,2) = gradL' * gradL;
% 
% 	lambda = A\R;
% 
% %	Aggiorno
% 	p(:,n+1) = p_temp + lambda(1)*[gradH(1,1);gradH(2,1)] + lambda(2)*[gradL(1,1);gradL(2,1)];
% 	q(:,n+1) = q_temp + lambda(1)*[gradH(3,1);gradH(4,1)] + lambda(2)*[gradL(3,1);gradL(4,1)];
% end
% 
% % Errori
% for n = 1:N+1
%     Hvals(n) = hamiltoniana_kepler(p(:,n), q(:,n));
%     Lvals(n) = ang_mom_kepler(p(:,n), q(:,n));
% end
% figure(2);
% subplot(2,1,1); plot((0:N)*h, abs(Hvals - H0)); title('Errore energia');
% subplot(2,1,2); plot((0:N)*h, abs(Lvals - L0)); title('Errore momento angolare');
% 
% figure(4);
% plot(q(1,:), q(2,:), 'b-'); % traiettoria
% hold on;
% hDot = plot(q(1,1), q(2,1), 'ro', 'MarkerSize',8, 'MarkerFaceColor','r'); % puntino iniziale
% axis equal;
% grid on;
% xlabel('q_1'); ylabel('q_2');
% title('Eulero esplicito con proiezione su H e L - Traiettoria');
% % 
% for k = 1:size(q,2)
% 	set(hDot, 'XData', q(1,k), 'YData', q(2,k)); % aggiorna posizione puntino
% 	drawnow;
% 	pause(0.01); % pausa per rendere visibile il movimento, regola se vuoi
% end
% 
% 
% 
% % -------------------------------------------------------------------------
% %				EULERO SIMPLETTICO CON PROIEZIONE SU H ED L
% % -------------------------------------------------------------------------
for n = 1 : N
	% ------------- EULERO SIMPLETTICO ------------------
	r2 = q(1,n)^2 + q(2,n)^2;
    r = sqrt(r2);
    coeff = (1 / r^3) + (0.0075 / r^5);
    gradV = coeff * q(:,n);

    p_temp = p(:,n) - h * gradV;
    q_temp = q(:,n) + h * p_temp;

	% ------------- PROIEZIONE -----------------------
	% Calcolo scostamenti
	RH = hamiltoniana_kepler(p_temp,q_temp) - H0;
	RL = ang_mom_kepler(p_temp,q_temp) - L0;

	R = -[RH; RL];

	% Devo risolvere il sistema [grad H^T grad H, grad H^T grad L; grad L^T grad H, grad L^T grad L] lambda = -[RH; RL]
	gradH_p = p_temp;
    gradH_q = ((1 / r^3) + (0.0075 / r^5)) * q_temp;
    gradH = [gradH_p; gradH_q];

    gradL_p = [-q_temp(2); q_temp(1)];
    gradL_q = [p_temp(2); -p_temp(1)];
    gradL = [gradL_p; gradL_q];

	A(1,1) = gradH' * gradH;
	A(1,2) = gradH' * gradL;
	A(2,1) = gradL' * gradH;
	A(2,2) = gradL' * gradL;

	lambda = A\R;

	% Aggiorno
	p(:,n+1) = p_temp + lambda(1)*[gradH(1,1);gradH(2,1)] + lambda(2)*[gradL(1,1);gradL(2,1)];
	q(:,n+1) = q_temp + lambda(1)*[gradH(3,1);gradH(4,1)] + lambda(2)*[gradL(3,1);gradL(4,1)];
end
% 
figure(5);
plot(q(1,:), q(2,:), 'b-'); % traiettoria
hold on;
% hDot = plot(q(1,1), q(2,1), 'ro', 'MarkerSize',8, 'MarkerFaceColor','r'); % puntino iniziale
axis equal;
grid on;
xlabel('q_1'); ylabel('q_2');
title('Eulero simplettico con proiezione su H e L - Traiettoria');

% for k = 1:size(q,2)
%     set(hDot, 'XData', q(1,k), 'YData', q(2,k)); % aggiorna posizione puntino
%     drawnow;
%     pause(0.01); % pausa per rendere visibile il movimento, regola se vuoi
% end
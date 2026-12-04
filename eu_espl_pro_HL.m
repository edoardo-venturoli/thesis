clear all
close all
clc

% -------------------------------------------------------------------------
%						DATI INIZIALI
% -------------------------------------------------------------------------
e = 0.6;			% eccentricità
t = 1000;			% intervallo di tempo eulero esplicito
h = 0.02;			% passo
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

p_temp = p(:,1);
for n = 1 : N
	% ------------- EULERO ESPLICITO ------------------
	r2 = q(1,n)^2 + q(2,n)^2;
    r = sqrt(r2);
    coeff = (1 / r^3) + (0.0075 / r^5);

    % Derivata del potenziale
    gradV = coeff * q(:,n);

    % Aggiornamento con Eulero esplicito
    q_temp = q(:,n) + h * p_temp;
    p_temp = p_temp - h * gradV;

	% ------------- PROIEZIONE -----------------------
	% Calcolo scostamenti
	RH = hamiltoniana_kepler(p_temp,q_temp) - H0;
	RL = ang_mom_kepler(p_temp,q_temp) - L0;

	R = -[RH; RL];

	% Devo risolvere il sistema [grad H^T grad H, grad H^T grad L; grad L^T grad H, grad L^T grad L] lambda = -[RH; RL]
	gradH_p = p_temp;
    gradH_q = ((1 / r^3) + (0.005 / r^5)) * q_temp;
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

figure(4);
plot(q(1,:), q(2,:), 'b-'); % traiettoria
hold on;
hDot = plot(q(1,1), q(2,1), 'ro', 'MarkerSize',8, 'MarkerFaceColor','r'); % puntino iniziale
axis equal;
grid on;
xlabel('q_1'); ylabel('q_2');
title('Orbita con puntino animato');

for k = 1:size(q,2)
    set(hDot, 'XData', q(1,k), 'YData', q(2,k)); % aggiorna posizione puntino
    drawnow;
    pause(0.01); % pausa per rendere visibile il movimento, regola se vuoi
end
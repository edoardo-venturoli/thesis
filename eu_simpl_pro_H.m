clear all
close all
clc

% -------------------------------------------------------------------------
%						DATI INIZIALI
% -------------------------------------------------------------------------
e = 0.6;			% eccentricità
t = 200;			% intervallo di tempo eulero esplicito
h = 0.03;			% passo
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

for n = 1 : N
	% ------------- EULERO SIMPLETTICO ------------------
	r2 = q(1,n)^2 + q(2,n)^2;
    r = sqrt(r2);
    coeff = (1 / r^3) + (0.0075 / r^5);
    gradV = coeff * q(:,n);
	
    p_temp = p(:,n) - h * gradV;
    q_temp = q(:,n) + h * p_temp;

% Calcola r e gradiente di H in (p_temp, q_temp)
r_temp = norm(q_temp);
gradH_p = p_temp;
gradH_q = ( (1 / r_temp^3) + (0.0075 / r_temp^5) ) * q_temp;
gradH = [gradH_p; gradH_q];

H_temp = hamiltoniana_kepler(p_temp, q_temp);
deltaH = H_temp - H0;

lambda = - deltaH / (gradH' * gradH);

correction = lambda * gradH;

p(:, n+1) = p_temp + correction(1:2);
q(:, n+1) = q_temp + correction(3:4);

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
function H = hamiltoniana_kepler(p,q)
% CALCOLA LA FUNZIONE HAMILTONIANA PER IL PROBLEMA KEPLERIANO 
% H(p,q) = (p_1^2+p_2^2)/2 - 1/sqrt(q_1^2+q_2^2) -
% 0.005/2sqrt((q_1^2+q_2^2)^3)
	H = (p(1)^2 + p(2)^2)/2 - 1/(sqrt(q(1)^2+q(2)^2)) - 0.005/(2*sqrt((q(1)^2+q(2)^2)^3));
end


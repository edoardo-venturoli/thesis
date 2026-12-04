function H = hamiltoniana_kepler_no_pert(p,q)
% CALCOLA LA FUNZIONE HAMILTONIANA PER IL PROBLEMA KEPLERIANO 
% H(p,q) = (p_1^2+p_2^2)/2 - 1/sqrt(q_1^2+q_2^2) 
	H = (p(1)^2 + p(2)^2)/2 - 1/(sqrt(q(1)^2+q(2)^2));
end


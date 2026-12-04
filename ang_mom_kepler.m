function L = ang_mom_kepler(p,q)
% CALCOLA IL MOMENTO ANGOLARE PER IL PROBLEMA KEPLERIANO L(p,q) = q_1p_2 -
% q_2p_1
	L = q(1)*p(2) - q(2)*p(1);
end


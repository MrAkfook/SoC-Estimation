function Vt = simulateVt(p, I, dt, SoC, ocvFcn)
% Forward-simulate terminal voltage of a 2nd-order Thevenin ECM.
%   V_t(k)   = OCV(SoC(k)) - R0*I(k) - V1(k) - V2(k)
%   V_i(k+1) = a_i*V_i(k) + R_i*(1-a_i)*I(k),  a_i = exp(-dt(k)/tau_i)
% Parameter vector p = [R0, R1, tau1, R2, tau2].  Sign: I > 0 = discharge.
% States V1, V2 start at 0 (profile assumed to begin from rest).
    R0 = p(1); R1 = p(2); tau1 = p(3); R2 = p(4); tau2 = p(5);
    N  = numel(I);
    V1 = 0; V2 = 0;
    Vt = zeros(N,1);
    ocv = ocvFcn(SoC);                 % precompute OCV trace (SoC is fixed)
    for k = 1:N
        Vt(k) = ocv(k) - R0*I(k) - V1 - V2;
        a1 = exp(-dt(k)/tau1);
        a2 = exp(-dt(k)/tau2);
        V1 = a1*V1 + R1*(1-a1)*I(k);
        V2 = a2*V2 + R2*(1-a2)*I(k);
    end
end

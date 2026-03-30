% lk_hamiltonian_evolution.m
%
% Valence-band mixing effects on hole dynamics in a GaAs quantum well,
% using the 2-band Luttinger-Kohn Hamiltonian.
%
% Corrected physics
% -----------------
%   At finite in-plane wavevector k||, the HH and LH sub-bands are coupled
%   by the off-diagonal mixing term:
%
%       H_mix = -sqrt(3)*gamma2 * hbar^2 * k||^2 / (2*m0)
%           (for k along x, ky = 0)
%
%   The 2-band Hamiltonian at each k|| value is:
%
%       H = [ E_hh(k||)   H_mix   ]
%           [ H_mix       E_lh(k||)]
%
%   where the in-plane dispersions E_hh, E_lh include the sub-band ground-
%   state energy (from z-quantisation in a 20 nm well) plus the in-plane
%   kinetic energy with the appropriate in-plane effective masses.
%
% Outputs
%   Figure 1 — Energy dispersion E(k||): no-mixing (dashed) vs mixing (solid)
%              showing HH-LH anticrossing.
%   Figure 2 — Time evolution of P_HH(t) and P_LH(t) starting from a
%              pure HH state at the anticrossing wavevector k||*:
%              no-mixing (P_HH = 1 always) vs with mixing (Rabi oscillation).
%
% Reference
% ---------
%   Chen et al., "Valence-band mixing effects on hole oscillations in
%   coupled double quantum wells," Phys. Rev. B 48, 18302 (1993).

close all;

% -------------------------------------------------------------------------
% Physical constants
% -------------------------------------------------------------------------
hbar  = 1.054571817e-34;
eV_J  = 1.60218e-19;
m0    = 9.10938e-31;

% -------------------------------------------------------------------------
% GaAs Luttinger parameters
% -------------------------------------------------------------------------
gamma1 = 6.85;
gamma2 = 2.10;
gamma3 = 2.90;

% Effective masses
m_hh_z  = m0 / (gamma1 - 2*gamma2);   % z-direction HH  (0.377 m0)
m_lh_z  = m0 / (gamma1 + 2*gamma2);   % z-direction LH  (0.090 m0)
m_hh_xy = m0 / (gamma1 + gamma2);     % in-plane HH     (0.112 m0)
m_lh_xy = m0 / (gamma1 - gamma2);     % in-plane LH     (0.211 m0)

% -------------------------------------------------------------------------
% Ground-state sub-band energies in a 20 nm GaAs well (infinite-well approx)
% -------------------------------------------------------------------------
L_w   = 20e-9;
E_HH1 = (pi * hbar)^2 / (2 * m_hh_z * L_w^2);   % ~2.5 meV
E_LH1 = (pi * hbar)^2 / (2 * m_lh_z * L_w^2);   % ~10.5 meV

% -------------------------------------------------------------------------
% In-plane dispersion E(k||) for HH and LH sub-bands
% -------------------------------------------------------------------------
k_range = linspace(0, 8e8, 500);   % 0 to 0.8 nm^-1

alpha_hh = hbar^2 / (2 * m_hh_xy);
alpha_lh = hbar^2 / (2 * m_lh_xy);

E_hh_k = E_HH1 + alpha_hh * k_range.^2;   % HH dispersion (no mixing)
E_lh_k = E_LH1 + alpha_lh * k_range.^2;   % LH dispersion (no mixing)

% Mixing term: H_mix(k||) = -sqrt(3)*gamma2*hbar^2*k^2/(2*m0)  [kx=k, ky=0]
H_mix_k = -sqrt(3) * gamma2 * hbar^2 * k_range.^2 / (2 * m0);

% Eigenvalues of the 2x2 H with mixing
E_avg = (E_hh_k + E_lh_k) / 2;
E_half = (E_hh_k - E_lh_k) / 2;
E_plus  = E_avg + sqrt(E_half.^2 + H_mix_k.^2);
E_minus = E_avg - sqrt(E_half.^2 + H_mix_k.^2);

% -------------------------------------------------------------------------
% Figure 1 — dispersion: anticrossing
% -------------------------------------------------------------------------
figure(1);
plot(k_range*1e-9, E_hh_k/eV_J*1e3, 'r--', 'LineWidth', 1.5, ...
    'DisplayName', 'HH (no mixing)');
hold on;
plot(k_range*1e-9, E_lh_k/eV_J*1e3, 'b--', 'LineWidth', 1.5, ...
    'DisplayName', 'LH (no mixing)');
plot(k_range*1e-9, E_plus/eV_J*1e3,  'r-',  'LineWidth', 2.0, ...
    'DisplayName', 'E_+ (with mixing)');
plot(k_range*1e-9, E_minus/eV_J*1e3, 'b-',  'LineWidth', 2.0, ...
    'DisplayName', 'E_- (with mixing)');
xlabel('k_{||} (nm^{-1})');
ylabel('Energy (meV)');
title('HH-LH dispersion: no-mixing vs band mixing (GaAs, 20 nm well)');
legend('Location','northwest');
grid on;
ylim([0, 30]);
hold off;

% -------------------------------------------------------------------------
% Anticrossing wavevector k||*
% -------------------------------------------------------------------------
% Find k||* where |E_hh - E_lh| is smallest (the band crossing without mixing)
[~, idx_cross] = min(abs(E_hh_k - E_lh_k));
k_star = k_range(idx_cross);

E_hh_star = E_HH1 + alpha_hh * k_star^2;
E_lh_star = E_LH1 + alpha_lh * k_star^2;
H_mix_star = -sqrt(3) * gamma2 * hbar^2 * k_star^2 / (2 * m0);

fprintf('Anticrossing at k||* = %.3f nm^-1\n', k_star*1e-9);
fprintf('|H_mix| at k||*     = %.3f meV\n', abs(H_mix_star)/eV_J*1e3);
fprintf('Expected Rabi period = %.1f fs\n', pi*hbar/abs(H_mix_star)*1e15);

% -------------------------------------------------------------------------
% Time evolution — pure HH state at k||*
% -------------------------------------------------------------------------
H_at_kstar = [E_hh_star,   H_mix_star;
              H_mix_star,   E_lh_star];

% Total time: 3 Rabi periods
T_rabi  = pi * hbar / abs(H_mix_star);
T_total = 3 * T_rabi;
Nt      = 1000;
t_vec   = linspace(0, T_total, Nt);

psi0_state = [1; 0];   % pure HH

P_HH_mix = zeros(1, Nt);
P_LH_mix = zeros(1, Nt);
P_HH_nom = zeros(1, Nt);
P_LH_nom = zeros(1, Nt);

% No-mixing Hamiltonian
H_nomix = diag([E_hh_star, E_lh_star]);

for ti = 1:Nt
    t = t_vec(ti);
    psi_mix  = expm(-1i * H_at_kstar * t / hbar) * psi0_state;
    psi_nom  = expm(-1i * H_nomix    * t / hbar) * psi0_state;
    P_HH_mix(ti) = abs(psi_mix(1))^2;
    P_LH_mix(ti) = abs(psi_mix(2))^2;
    P_HH_nom(ti) = abs(psi_nom(1))^2;
    P_LH_nom(ti) = abs(psi_nom(2))^2;
end

% -------------------------------------------------------------------------
% Figure 2 — Rabi oscillation between HH and LH
% -------------------------------------------------------------------------
figure(2);
t_fs = t_vec * 1e15;   % convert to femtoseconds

subplot(2,1,1);
plot(t_fs, P_HH_nom, 'r--', 'LineWidth', 1.5, 'DisplayName', 'HH (no mixing)');
hold on;
plot(t_fs, P_LH_nom, 'b--', 'LineWidth', 1.5, 'DisplayName', 'LH (no mixing)');
ylabel('Probability');
title(sprintf('No band mixing  (k_{||}^* = %.2f nm^{-1})', k_star*1e-9));
legend('Location','east');
ylim([-0.05, 1.1]);
grid on;
hold off;

subplot(2,1,2);
plot(t_fs, P_HH_mix, 'r-', 'LineWidth', 2.0, 'DisplayName', 'HH (with mixing)');
hold on;
plot(t_fs, P_LH_mix, 'b-', 'LineWidth', 2.0, 'DisplayName', 'LH (with mixing)');
xlabel('Time (fs)');
ylabel('Probability');
title('With band mixing: HH \leftrightarrow LH Rabi oscillation');
legend('Location','east');
ylim([-0.05, 1.1]);
grid on;
hold off;

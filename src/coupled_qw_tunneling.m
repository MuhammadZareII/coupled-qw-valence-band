% coupled_qw_tunneling.m
%
% Time evolution of heavy-hole (HH) and light-hole (LH) wavepackets in a
% symmetric GaAs/AlGaAs coupled double quantum well.
%
% Corrected physics
% -----------------
%   - 1D finite-difference Schrödinger equation along z (growth direction)
%   - HH and LH effective masses from Luttinger-Kohn parameters:
%       m_hh = m0 / (gamma1 - 2*gamma2)   [heavy along z]
%       m_lh = m0 / (gamma1 + 2*gamma2)   [light along z]
%   - Exact time evolution via eigendecomposition (no time-step error)
%   - Initial Gaussian wavepacket centred in Well 1
%   - Tunnelling probability = integral of |psi|^2 over Well 2
%
% Note on parameters
% ------------------
%   The original 25 Å well width is too thin to confine the LH sub-band
%   (E_LH1 > V_barrier with m_lh = 0.09 m0). Wells of 10 nm are used so
%   that both HH and LH have bound states. Barrier is 2 nm so that both
%   carriers show visible oscillations within a few picoseconds.
%
% Structure
% ---------
%   [5 nm pad | 10 nm Well 1 | 2 nm barrier | 10 nm Well 2 | 5 nm pad]
%   Barrier height: 0.20 eV (GaAs/Al~0.15GaAs)
%
% Outputs
%   - Figure 1 : potential profile + initial HH/LH Gaussian wavepackets
%   - Figure 2 : HH and LH tunnelling probabilities vs time
%
% Reference
% ---------
%   Chen et al., "Valence-band mixing effects on hole oscillations in
%   coupled double quantum wells," Phys. Rev. B 48, 18302 (1993).

close all;

% -------------------------------------------------------------------------
% Physical constants
% -------------------------------------------------------------------------
hbar  = 1.054571817e-34;   % J·s
eV_J  = 1.60218e-19;       % J per eV
m0    = 9.10938e-31;       % kg

% -------------------------------------------------------------------------
% GaAs Luttinger parameters and z-direction effective masses
% -------------------------------------------------------------------------
gamma1 = 6.85;
gamma2 = 2.10;
m_hh   = m0 / (gamma1 - 2*gamma2);   % 0.377 m0  (heavy along z)
m_lh   = m0 / (gamma1 + 2*gamma2);   % 0.090 m0  (light along z)

% -------------------------------------------------------------------------
% Structure (SI units)
% -------------------------------------------------------------------------
V_bar = 0.20 * eV_J;   % barrier height (J)
L_pad = 5e-9;           % outer padding (m)
L_w   = 10e-9;          % well width    (m)
L_b   = 2e-9;           % barrier width (m)

dz    = 0.05e-9;        % grid step = 0.05 nm
z_max = 2*L_pad + 2*L_w + L_b;
z     = (0 : dz : z_max)';
N     = length(z);

% -------------------------------------------------------------------------
% Potential profile (V = 0 inside wells, V_bar outside/barrier)
% -------------------------------------------------------------------------
V = V_bar * ones(N, 1);
z1s = L_pad;           z1e = L_pad + L_w;           % Well 1
z2s = z1e + L_b;       z2e = z2s  + L_w;            % Well 2
in_w1 = (z >= z1s & z < z1e);
in_w2 = (z >= z2s & z < z2e);
V(in_w1) = 0;
V(in_w2) = 0;

% -------------------------------------------------------------------------
% Build finite-difference Hamiltonians  H = -hbar^2/(2m) d^2/dz^2 + V
% -------------------------------------------------------------------------
build_H = @(m) ...
    diag( hbar^2/(m*dz^2) + V ) ...
    - diag( hbar^2/(2*m*dz^2) * ones(N-1,1),  1) ...
    - diag( hbar^2/(2*m*dz^2) * ones(N-1,1), -1);

H_hh = build_H(m_hh);
H_lh = build_H(m_lh);

% -------------------------------------------------------------------------
% Eigendecomposition (exact time evolution)
% -------------------------------------------------------------------------
[Phi_hh, E_hh_mat] = eig(H_hh);  E_hh = diag(E_hh_mat);
[Phi_lh, E_lh_mat] = eig(H_lh);  E_lh = diag(E_lh_mat);

% -------------------------------------------------------------------------
% Initial Gaussian wavepackets centred in Well 1
% -------------------------------------------------------------------------
z0    = z1s + L_w/2;   % centre of Well 1
sigma = 1.5e-9;         % 1.5 nm width
psi0  = exp(-(z - z0).^2 / (2*sigma^2));
psi0  = psi0 / norm(psi0);   % discrete normalisation

c_hh = Phi_hh' * psi0;
c_lh = Phi_lh' * psi0;

% -------------------------------------------------------------------------
% Figure 1 — potential profile + initial wavefunctions
% -------------------------------------------------------------------------
figure(1);
yyaxis left;
fill([z; flipud(z)]*1e9, [V; flipud(zeros(N,1))]/eV_J, ...
     [0.85 0.85 0.85], 'EdgeColor', 'none', 'DisplayName', 'Barrier');
hold on;
plot(z*1e9, V/eV_J, 'k-', 'LineWidth', 1.5, 'DisplayName', 'Potential');
ylabel('Potential (eV)');
ylim([-0.05, 0.40]);

yyaxis right;
scale = 0.08 / max(abs(psi0));
plot(z*1e9, psi0*scale, 'r-',  'LineWidth', 1.8, 'DisplayName', 'HH \psi_0');
plot(z*1e9, psi0*scale, 'b--', 'LineWidth', 1.8, 'DisplayName', 'LH \psi_0');
ylabel('Wavepacket amplitude (a.u.)');
ylim([-0.15, 0.15]);

xlabel('z (nm)');
title('Double QW potential and initial wavepackets');
legend('Location','northeast');
grid on;
hold off;

% -------------------------------------------------------------------------
% Time evolution and tunnelling probability
% -------------------------------------------------------------------------
T_total = 5e-12;    % 5 ps
dt_out  = 5e-15;    % output every 5 fs
t_vec   = 0 : dt_out : T_total;

prob_hh = zeros(size(t_vec));
prob_lh = zeros(size(t_vec));

for ti = 1:length(t_vec)
    t = t_vec(ti);
    psi_hh_t = Phi_hh * (c_hh .* exp(-1i * E_hh * t / hbar));
    psi_lh_t = Phi_lh * (c_lh .* exp(-1i * E_lh * t / hbar));
    prob_hh(ti) = sum(abs(psi_hh_t(in_w2)).^2) / sum(abs(psi_hh_t).^2);
    prob_lh(ti) = sum(abs(psi_lh_t(in_w2)).^2) / sum(abs(psi_lh_t).^2);
end

% -------------------------------------------------------------------------
% Figure 2 — tunnelling probabilities
% -------------------------------------------------------------------------
figure(2);
plot(t_vec*1e12, prob_hh, 'r-',  'LineWidth', 1.8, 'DisplayName', 'HH');
hold on;
plot(t_vec*1e12, prob_lh, 'b--', 'LineWidth', 1.8, 'DisplayName', 'LH');
xlabel('Time (ps)');
ylabel('Tunnelling probability');
title('HH and LH tunnelling in coupled double QW');
legend('Location','best');
ylim([0, 1]);
grid on;
hold off;

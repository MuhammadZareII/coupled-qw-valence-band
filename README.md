# Valence-Band Mixing in Coupled Quantum Wells

MATLAB implementation of the Luttinger-Kohn (LK) Hamiltonian for hole dynamics in a GaAs/AlGaAs coupled double quantum well, reproducing the valence-band mixing results of Chen et al. (1993). A 2D FDTD + SEMC plasmonic waveguide simulation is also included as a supplementary exercise.

Based on:

> Y. C. Chen, P. Y. Yu, and K. Bhattacharya, "Valence-band mixing effects on the hole oscillations in coupled double quantum wells," *Phys. Rev. B*, vol. 48, no. 24, pp. 18302–18308, 1993.

Copies of the reference papers are in [`paper/`](paper/).

---

## Physics Overview

### Structure

A symmetric GaAs/AlGaAs coupled double quantum well:

```
|  Well 1 (GaAs, 25 Å)  |  Barrier (AlGaAs, 15 Å, 0.2506 eV)  |  Well 2 (GaAs, 25 Å)  |
```

### Luttinger-Kohn Hamiltonian

The valence-band Hamiltonian for the 2-band (HH, LH) system:

$$H = \begin{pmatrix} E_{hh} & H_{mix} \\ H_{mix}^* & E_{lh} \end{pmatrix}$$

where

$$E_{hh} = -\frac{\hbar^2}{2m_0}(\gamma_1 + 4\gamma_2)(k_x^2 + k_y^2) + V, \quad
E_{lh} = -\frac{\hbar^2}{2m_0}(\gamma_1 - 2\gamma_2)(k_x^2 + k_y^2) + V$$

$$H_{mix} = \frac{\sqrt{3}\,\gamma_3\,\hbar^2}{2m_0}(k_x - ik_y)^2$$

**GaAs Luttinger parameters**

| Parameter | Value |
|---|---|
| γ₁ | 6.85 |
| γ₂ | 2.10 |
| γ₃ | 2.90 |

### Carrier dynamics

- Initial Gaussian wavepackets centred in Well 1
- Time evolution via matrix exponential: $U(dt) = e^{-iH\,dt/\hbar}$
- Tunnelling probability tracked as the fraction of $|\psi|^2$ inside Well 2

---

## Scripts

| Script | Description |
|---|---|
| [`src/coupled_qw_tunneling.m`](src/coupled_qw_tunneling.m) | HH and LH tunnelling probability in a double QW — entry point |
| [`src/lk_hamiltonian_evolution.m`](src/lk_hamiltonian_evolution.m) | Full LK time evolution: probability density maps with and without band mixing |
Run any script directly in MATLAB (no additional toolboxes required).

---

## Project Structure

```
coupled-qw-valence-band/
├── src/
│   ├── coupled_qw_tunneling.m      HH/LH tunnelling — double QW (entry point)
│   └── lk_hamiltonian_evolution.m  LK Hamiltonian time evolution, mixing vs. no-mixing
├── paper/
│   ├── chen1993.pdf                Reference paper (Chen et al., Phys. Rev. B 1993)
│   └── rabel2010_diplomarbeit.pdf  Background thesis (Rabel, 2010)
├── docs/
│   └── valenceband_report.pdf      Project report
└── README.md
```

## Requirements

MATLAB R2019b or later (no additional toolboxes).

# Radioengineering_2026

MATLAB source code for the paper:

> **"Performance Modeling and Analysis of Distributed Integrated Sensing and Communication Networks with Directional Antennas"**
> Qiu Wang, Zhaoyang Wang, Yaping Song, Lei Chen
> *Radioengineering*, 2026.

This repository reproduces all the analytical results and figures in the paper.

---

## Requirements

- MATLAB **R2025a** (or later)
- No additional toolboxes are required (only base MATLAB functions are used).

---

## Getting started

Each script is standalone: run it directly from the repository folder. Scripts plot the results and, where applicable, also run the corresponding Monte Carlo simulations.

| Script | Produces | Description |
|--------|----------|-------------|
| `pd.m` | Fig. 3 | Detection probability $\mathbb{P}_\mathrm{D}$ vs. antenna beamwidth (directional + omnidirectional) |
| `Pc.m` | Fig. 4 | Communication probability $\mathbb{P}_\mathrm{C}$ vs. antenna beamwidth |
| `Pc_Pd.m` | Fig. 5 | $\mathbb{P}_\mathrm{D}$ and $\mathbb{P}_\mathrm{C}$ vs. beamwidth ($\alpha=3$) |
| `Pc_Pd_lambda.m` | Fig. 6 | $\mathbb{P}_\mathrm{D}$ and $\mathbb{P}_\mathrm{C}$ vs. node density ($\alpha=3$) |
| `lambda_beam_pi.m` | Fig. 7 | Maximum feasible beamwidth vs. node density |
| `beam_lambda.m` | Fig. 8 | Maximum feasible node density vs. beamwidth |
| `bandwidth_tradeoff.m` | Figs. 9--10 | Bandwidth-allocation trade-off between detection and communication |

---

## Key formulas implemented

The detection probability (Theorem 1) and the communication probability (Theorem 2) are the product of a **noise term** and an **interference term**:

$$\mathbb{P}_\mathrm{D}=\exp\!\left(-\frac{\zeta x_0^{2\alpha}N_\mathrm{D}}{\bar\sigma G_\mathrm{t}G_\mathrm{r}}\right)
\exp\!\left(-\frac{\theta_\mathrm{d}^2}{2\pi}\lambda\int_0^R\frac{4\pi\xi x_0^{2\alpha}r^{1-\alpha}}{\bar\sigma+4\pi\xi x_0^{2\alpha}r^{-\alpha}}\,\mathrm{d}r\right),$$

$$\mathbb{P}_\mathrm{C}=\exp\!\left(-\psi {x'_0}^{\alpha}N_\mathrm{C}\right)
\exp\!\left(-\frac{\theta_\mathrm{d}^2}{2\pi}\lambda\int_0^R\frac{\psi {x'_0}^{\alpha}P_\mathrm{t}G_\mathrm{t}G_\mathrm{r}\,r^{1-\alpha}}{1+\psi {x'_0}^{\alpha}P_\mathrm{t}G_\mathrm{t}G_\mathrm{r}\,r^{-\alpha}}\,\mathrm{d}r\right),$$

with $\zeta=\frac{\xi(4\pi)^3}{P_\mathrm{d}\lambda_\mathrm{w}^2}$, $\xi=\frac{2^{2T\beta/\eta}-1}{2TB_\mathrm{D}}$, and $\psi=\frac{2^{\gamma/B_\mathrm{C}}-1}{P_\mathrm{t}G_\mathrm{t}G_\mathrm{r}}$.

> **Note:** the detection **noise term** must not be omitted. For the omnidirectional case ($G_\mathrm{t}=G_\mathrm{r}=1$) with $\alpha=5$ it equals $\exp(-3.779)\approx0.0228$, and it is what caps the $\alpha=5$ maximum-feasible-beamwidth curve below $\pi$ in Fig. 7.

---

## System parameters

The simulation parameters are those of Table 3 in the paper, e.g.:

- Detection bandwidth $B_\mathrm{D}=10^7$ Hz, communication bandwidth $B_\mathrm{C}=10^6$ Hz
- Detection / communication transmit power $P_\mathrm{d}=P_\mathrm{t}=0.1$ W
- Detection distance $x_0=10$ m, communication distance $x'_0=10$ m
- Average target RCS $\bar\sigma=10$ dBsm
- Network radius $R=200$ m
- Duty cycle $\eta=0.01$, pulse duration $T=10^{-6}$ s
- Detection-rate threshold $\beta=10^3$ bit/s, communication-rate threshold $\gamma=10^6$ bit/s

---

## Notes

The code in this repository is the version used to generate the figures in the accepted manuscript. It is provided for reproducibility and will be finalized (cleaned and documented) upon publication.

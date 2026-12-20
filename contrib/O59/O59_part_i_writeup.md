# MAIS-O59 part (i): stationary directions, transverse stability and open-set attraction for two quadratic neurons on $C_5$

*Work on a MAIS problem (MAIS-O59, posed in MAIS-A5 as Problem 6.1). 19–20 Dec 2026. AI-generated (Claude Fable 5.2, directed by Nicola Bernini); no human has verified the proofs. Not affiliated with or endorsed by MAISI.*

Status labels: **[PROVED]** = complete elementary argument given here; **[CHECK]** = numerical, reproducible with the scripts in this folder (50-digit `mpmath` unless stated; float64 where stated); **[HEURISTIC]** = standard asymptotic reasoning, not written out as a proof.

## 0. Bottom line

1. **Linearisation.** At a stationary direction $q$ of radius $r$, $J_\perp(q;r) = -P_{q^\perp}\,(r\,H(rq) + \mu\,I)\,P_{q^\perp}$ with $\mu = -\langle \nabla L_0(rq), q\rangle = \dot r$. It is symmetric. The four gauge directions are eigenvectors with eigenvalue exactly $-\mu$ (not $0$), and the two per-neuron rescaling directions $(u_i, v_i, -2w_i)$ are eigenvectors with eigenvalue exactly $-2\mu$. There are no exact zero (Goldstone) modes at finite $r$: the symmetry group is finite (order 1600). **[PROVED]**
2. **Exactly single-frequency stationary directions.** The only ones found are the trivial cone $\mathcal T$ of critical points with identically zero centred logits ($L_0 = \log 5$), which are strict saddles **[PROVED]**. Pure Case S / Case D directions are stationary only in the scaling limit $r \to 0^+$; for $r > 0$ the stationarity defect is $c\,r^5$ with explicit $c > 0$ **[PROVED at leading order]** (in two Case S relative-phase classes the $r^5$ coefficient vanishes and the defect is $\approx 10^{-5}\,r^8$ **[CHECK]**), and a multistart search finds no exactly pure stationary direction for $r \in \lbrace 0.5, 1, 2, 3, 5, 8, 12\rbrace$ **[CHECK]**. Each pure family continues to a branch with forced impurity $r^6/20250$ (Case S) and $r^6/9000$ (Case D) to leading order.
3. **Small $r$.** Every Case S and Case D branch is a saddle with exactly one $O(r^2)$ unstable direction, the norm ratio between the two neurons, eigenvalue $+r^2/(5\sqrt{15})\,(1+O(r^3))$. All twelve transverse frequency-mixing modes are stable, eigenvalue $-r^2/(5\sqrt{15})\,(1+O(r^3))$. **[PROVED at leading order, CHECK]**
4. **Finite $r$.** The norm-ratio mode stabilises near $r \approx 1.8$. One Case S member ($S^\dagger$) is linearly stable for every $r > 1.784244$ (followed to $r = 29$), becomes separating at $r = 7.0084$, and converges to a strict local maximiser of the normalised margin with $\gamma = 8.4035\times 10^{-4}$ and both neurons $96.69\%$ on one frequency class. The least-unstable Case D member ($D^\star$) is stable only for $r \in (1.86977, 2.95762) \cup (3.56326, 3.93782)$, has two unstable directions beyond, and never separates. **[CHECK]**
5. **$r \to \infty$.** If both centred readouts $w_1^\circ, w_2^\circ$ are single-frequency (same class or different), the margin is $\le 0$ for every choice of $u_i, v_i$ **[PROVED]**. Hence no trajectory with $L_0 \to 0$ can converge to an exactly pure direction, for any of the four ordered assignments. In the $\delta$-relaxed sense, $([1],[1])$ and $([2],[2])$ attract open sets ($\delta = 0.0331$ at $S^\dagger_\infty$; $\delta = 0.0979$ at the issue #27 maximiser); no separating attractor of type $([1],[2])$ or $([2],[1])$ was found, and 0 of 99 separating gradient-flow runs from $N(0,I)$ ended there. **[CHECK / HEURISTIC]**
6. **Issue #27 cross-check.** The #27 maximiser $q_\ast$ was reproduced independently ($[\rho_1]$-energy $0.90205471030223586\ldots$, $\gamma = 8.4848\times10^{-4}$). It is *not* reached through an instability of the pure Case S family: its stationary branch exists only for $r > 4.703$, where it is born in a fold. The Case S continuation $S^\dagger$ has no transverse instability at any radius; its mixing is a forced response. **[CHECK]**

## Conventions

$\theta = (u_1,v_1,w_1,u_2,v_2,w_2) \in \mathbb R^{30}$, $f_\theta(a,b)(c) = \sum_i (u_i(a)+v_i(b))^2 w_i(c)$, $L_0 = \frac1{25}\sum_{a,b}\bigl[\log\sum_c e^{f(a,b)(c)} - f(a,b)(a+b)\bigr]$, $p(c|a,b)$ the softmax, $e(a,b)(c) = p(c|a,b) - \mathbf 1_{c=a+b}$.

Orthonormal real Fourier basis: $e_0 = 1/\sqrt5$, $c_k(a) = \sqrt{2/5}\cos(2\pi k a/5)$, $s_k(a) = \sqrt{2/5}\sin(2\pi ka/5)$, $k=1,2$. A vector $x = x_0e_0 + \sum_k (x_kc_k + x_k's_k)$ has complex amplitudes $X_k = x_k - i x_k'$, so that its $[\rho_k]$-part is $\sqrt{2/5}\,\mathrm{Re}(X_k e^{2\pi i k a/5})$ and $|X_k|^2$ is its energy in $[\rho_k]$. Capital letters $U_{ik}, V_{ik}, W_{ik}$ denote the amplitudes of $u_i, v_i, w_i$.

Constants: $\kappa_0 = \sqrt{2/125}$, $\lambda_0 = 1/(5\sqrt{15}) = 0.0516397779\ldots$

Symmetry generators (all orthogonal on $\mathbb R^{30}$, all preserve $L_0$): shifts $T_{s,t}$: $(u_i,v_i,w_i)(a,b,c) \mapsto (u_i(a-s), v_i(b-t), w_i(c-s-t))$; dilations $D_m$: $x \mapsto x(m^{-1}\cdot)$, $m \in (\mathbb Z/5)^\times$ ($D_2$ exchanges $[\rho_1]$ and $[\rho_2]$, $D_{-1}$ is the reflection); $\tau$: $u_i \leftrightarrow v_i$; swap of the two neurons; sign flips $s_i$: $(u_i,v_i)\mapsto -(u_i,v_i)$. They generate a group $\Gamma$ of order $25\cdot4\cdot2\cdot2\cdot4 = 1600$ **[CHECK: 1600 distinct actions, all preserve $L_0$]**. $D_2$ and the swap reduce the four ordered assignments to Case S (both neurons on $[\rho_1]$) and Case D (neuron 1 on $[\rho_1]$, neuron 2 on $[\rho_2]$).

## 1. The linearisation

### 1.1 Gradient and Hessian (exact, any $\theta$) [PROVED]

With $S_i(a,b) = u_i(a)+v_i(b)$, $g_i = S_i^2$, $M_i(a,b) = \sum_c e(a,b)(c)\,w_i(c)$:

$$
\frac{\partial L_0}{\partial w_i(c)} = \frac1{25}\sum_{a,b} g_i\,e(a,b)(c),\qquad
\frac{\partial L_0}{\partial u_i(a)} = \frac2{25}\sum_b S_i M_i,\qquad
\frac{\partial L_0}{\partial v_i(b)} = \frac2{25}\sum_a S_i M_i .
$$

$$
H(\theta) = \frac1{25}\sum_{a,b}\Bigl[\,J_{ab}^{\top}\bigl(\mathrm{diag}\,p_{ab} - p_{ab}p_{ab}^{\top}\bigr)J_{ab} + \sum_c e(a,b)(c)\,\nabla^2 f(a,b)(c)\Bigr],
$$

where $J_{ab} = \partial f(a,b)(\cdot)/\partial\theta$ has entries $2S_iw_i(c)$ (for $u_i(a)$ and $v_i(b)$) and $g_i\,\mathbf 1_{c=c'}$ (for $w_i(c')$), and the nonzero second derivatives of $f(a,b)(c)$ are $2w_i(c)$ for the pairs $(u_i(a),u_i(a)), (u_i(a),v_i(b)), (v_i(b),v_i(b))$ and $2S_i$ for $(u_i(a),w_i(c)), (v_i(b),w_i(c))$. Fourier coordinates are obtained by the orthogonal change of basis $B^{\oplus 6}$. Both formulas are implemented in `o59_core.py` (float64) and `o59_mp.py` (mpmath), and agree with finite differences of the bare loss to $10^{-29}$ (`verify_o59_spec.py`). **[CHECK]**

### 1.2 The spherical field and $J_\perp$ [PROVED]

$X_r(q) = P_{q^\perp}(-\nabla L_0(rq))$. A direction is stationary at radius $r$ iff $\nabla L_0(rq) = -\mu q$ with

$$
\mu(q,r) = -\langle\nabla L_0(rq),q\rangle = \frac{3}{25\,r}\sum_{a,b,c}\bigl(\mathbf 1_{c=a+b} - p_{rq}(c|a,b)\bigr) f_{rq}(a,b)(c) = \dot r
$$

(Euler's identity, $f$ is 3-homogeneous). Differentiating $X_r$ along a tangent vector $\delta$ at a stationary $q$ and using $\nabla L_0 \parallel q \perp \delta$:

$$
J_\perp(q;r) = -P_{q^\perp}\bigl(r\,H(rq) + \mu\,I\bigr)P_{q^\perp}\quad\text{on } T_qS^{29}.
$$

So $J_\perp$ is symmetric, its eigenvalues are real, and linear stability of the frozen-$r$ flow is negativity of all 29 eigenvalues. In the true flow $\dot q = X_r(q)/r$ and $\dot r = \mu$; a stationary direction at finite $r$ is an equilibrium of the true flow only if $\mu = 0$, i.e. $rq$ is a critical point of $L_0$.

### 1.3 Exact eigen-directions at every stationary direction [PROVED]

* **Gauge, eigenvalue $-\mu$ (×4).** $L_0$ is invariant under the translations $w_i \mapsto w_i + t\mathbf 1$ and $(u_i,v_i)\mapsto(u_i+t\mathbf 1, v_i - t\mathbf 1)$. For such a direction $\xi$: $\langle\nabla L_0,\xi\rangle \equiv 0$ and $H\xi \equiv 0$. If $\mu\ne0$, stationarity gives $q\perp\xi$, so $\xi$ is tangent and $J_\perp\xi = -\mu\xi$. Consequences: $w_i$ is centred and $\mathrm{mean}(u_i) = \mathrm{mean}(v_i)$ at every stationary direction with $\mu \neq 0$; the gauge modes are *not* zero modes. (Consistent with the true flow, where $\langle\theta,\xi\rangle$ is conserved, so $\langle q,\xi\rangle \propto 1/r$ decays at rate $\mu/r$.)
* **Rescaling, eigenvalue $-2\mu$ (×2).** $f$ is invariant under $(u_i,v_i,w_i)\mapsto(e^tu_i,e^tv_i,e^{-2t}w_i)$. With $Z_i = \mathrm{diag}(1,1,-2)$ on neuron $i$: $\langle\nabla L_0(\theta),Z_i\theta\rangle\equiv0$; differentiating, $H(\theta)Z_i\theta = -Z_i\nabla L_0(\theta)$. At a stationary direction this reads $rH(rq)\,\xi_i = \mu\,\xi_i$ with $\xi_i = Z_iq = (u_i,v_i,-2w_i)$, and $\langle q,\xi_i\rangle = \Vert u_i\Vert^2+\Vert v_i\Vert^2-2\Vert w_i\Vert^2 = 0$ (balancedness, which follows from the same identity when $\mu\ne0$). Hence $J_\perp\xi_i = -2\mu\,\xi_i$.
* **Dead neuron, eigenvalue $-\mu$ (×15).** If neuron $i$ vanishes, the $H$-block of that neuron is zero, so its 15 directions have eigenvalue $-\mu$.
* **Identical neurons, eigenvalue $+\mu$.** If the two neurons are equal ($n_1=n_2=n$), then along $\theta(t) = ((1+t)n,(1-t)n)$ one has $f_{\theta(t)} = (1+3t^2)f_{\theta(0)}$, so the antisymmetric direction $(n,-n)$ has $J_\perp$-eigenvalue exactly $+\mu$.

All four statements are visible in the numerical spectra below (e.g. $-0.100636479357 = -2\mu$ twice at $S^\dagger$, $r=1$). **[CHECK]**

### 1.4 Small-$r$ expansion [PROVED]

From the cumulant expansion of $\log\sum_c e^{f_c}$ around uniform $p$:

$$
L_0(\theta) = \log 5 - F(\theta) + F_6(\theta) + O(|\theta|^9),\qquad
F = \kappa_0\sum_{i=1,2}\sum_{k=1,2}\mathrm{Re}\bigl(U_{ik}V_{ik}\overline{W_{ik}}\bigr),\qquad
F_6 = \frac1{250}\sum_{i,j}\langle w_i^\circ,w_j^\circ\rangle\sum_{a,b}g_ig_j .
$$

($F = \frac1{25}\sum_{a,b}[f(a,b)(a+b) - \overline{f(a,b)}] = \sum_i\frac{2}{25}\sum_{a,b}u_i(a)v_i(b)w_i^\circ(a+b)$; DC components do not enter $F$.) Hence

$$
X_r(q) = r^2P\nabla F(q) - r^5P\nabla F_6(q) + O(r^8),\qquad
J_\perp = r^2\bigl(P\nabla^2F\,P - 3F\bigr) + O(r^5),\qquad \mu = 3r^2F(q) + O(r^5).
$$

### 1.5 Large-$r$ expansion [HEURISTIC, with CHECK]

Write $m_{ab,c}(q) = f_q(a,b)(a+b) - f_q(a,b)(c)$ (cubic forms), so $p(c|a,b) = e^{-r^3m_{ab,c}}/(1+\sum_{c'}e^{-r^3m_{ab,c'}})$. Three regimes for a fixed direction:

* **$\gamma(q) > 0$ (separating).** Off-argmax terms decay exponentially and only near-minimal margins matter: $L_0(rq)\simeq\frac1{25}\sum e^{-r^3m}$, $\mu\simeq\frac{3r^2}{25}\sum m\,e^{-r^3m}$, $rH(rq)\simeq\frac{r^2}{25}\sum e^{-r^3m}\bigl[r^3\nabla m\nabla m^{\top} - \nabla^2 m\bigr]$. On a stationary branch converging to a KKT point (multipliers $\lambda_k$ on the active set, $\sum\lambda_k\nabla m_k = 3\gamma q$), the tangent space splits: on the span of the projected differences of active gradients, $J_\perp/\mu \to -\infty$ like $-r^3$; on the complementary critical subspace, $J_\perp/\mu \to \frac{1}{3\gamma}\bigl(\sum_k\lambda_k\nabla^2m_k - 3\gamma I\bigr)$, the Lagrangian Hessian of the normalised-margin problem. Directional stability at $r=\infty$ is therefore the second-order sufficient condition for a strict local maximum of $\gamma$ on $S^{29}$. Check on $S^\dagger$: at $r = 21$ the leading eigenvalues of $J_\perp/\mu$ are $-1$ (×4), $-2$ (×2), $-4.08, -4.75, -7.82, -13.4, -17.5, -31.4$; the limiting Lagrangian values are $-1$ (×4), $-2$ (×2), $-4.559, -4.895, -8.125, -15.42, -18.41, -31.65$.
* **$\gamma(q) < 0$, no ties.** $L_0(rq) = r^3\,\mathcal H(q) + O(1)$ with $\mathcal H(q) = \frac1{25}\sum_{a,b}\max_c(-m_{ab,c})_+ > 0$, so $\mu \simeq -3r^2\mathcal H < 0$: the radius decreases. Such directions cannot be limits with $r\to\infty$.
* **$\gamma(q) = 0$ (ties).** $L_0(rq)\to\frac1{25}\sum_{a,b}\log(1+t_{ab})$, $t_{ab}$ = number of wrong classes tied with the right one, and $\mu\to0^+$: a loss plateau at infinity.

## 2. Block structure

### 2.1 No Goldstone modes; a hierarchy of soft modes

The cubic surrogate $F$ has a continuous symmetry: for each neuron $i$ and class $k$, $(U_{ik},V_{ik},W_{ik})\mapsto(e^{i\alpha}U_{ik},e^{i\beta}V_{ik},e^{i(\alpha+\beta)}W_{ik})$. Its critical points on the sphere therefore come in tori, and $r^{-2}J_\perp$ has two exact zero modes per active block as $r\to0$ **[PROVED]**. $L_0$ itself only has the discrete shifts ($\alpha,\beta\in\frac{2\pi}{5}\mathbb Z$, the same for both neurons), so at $r>0$ these become soft modes with nonzero eigenvalues **[CHECK: all 29 eigenvalues are nonzero at all ten spec points]**. Orders at which they are lifted:

| Mode | Case S | Case D |
| --- | --- | --- |
| relative phase $y=\Delta\varphi-\Delta\psi$ | $r^5$, exact coefficient (Section 3.2) | $r^8$ |
| relative readout phase $x=\Delta\chi$ | $r^5$ in classes C, I; $r^8$ in classes A, B (quartic degeneracy) | $r^8$ |
| common phases (2 modes) | $r^{14}$ (aliasing needs five frequency quanta: fifth cumulant) | $r^8$ (third cumulant: $\sum_cw_1^2w_2\ne0$, $\sum_cw_1w_2^2\ne0$) |

**[CHECK]** for the exponents 8 and 14 (ratios of eigenvalues at $r=0.05,0.1,0.2$); the mechanism is **[HEURISTIC]**.

### 2.2 Leading-order blocks ($r\to0$) [PROVED]

$F$ is a sum over the four blocks $(i,k)$ of $\kappa_0\mathrm{Re}(UV\overline W)$ in disjoint variables. Critical points of $F$ on $S^{29}$ with $F\ne0$: choose a set of active blocks; in each, $|U|=|V|=|W|=A$ and $\arg W=\arg U+\arg V$; with two active blocks $A = 1/\sqrt6$ and $3F=\kappa_0A=\lambda_0$. Case S = blocks $(1,1),(2,1)$; Case D = blocks $(1,1),(2,2)$. In an active block, at $U=V=W=A$ and perturbation $(a_j+ib_j)_{j=1,2,3}$:

$$
\nabla^2\bigl(\kappa_0\mathrm{Re}\,UV\overline W\bigr) = \lambda_0\left[\begin{pmatrix}0&1&1\\1&0&1\\1&1&0\end{pmatrix}_{(a)}\oplus\begin{pmatrix}0&-1&1\\-1&0&1\\1&1&0\end{pmatrix}_{(b)}\right],
$$

with eigenvalues $\lambda_0\lbrace2,-1,-1\rbrace\oplus\lambda_0\lbrace1,1,-2\rbrace$; inactive blocks and DC coordinates have zero Hessian. Subtracting $3F=\lambda_0$:

| Block of $\lim r^{-2}J_\perp$ | dim | eigenvalue $/\lambda_0$ | type |
| --- | --- | --- | --- |
| norm ratio $(\hat n_1,-\hat n_2)/\sqrt2$ | 1 | $+1$ | longitudinal, **unstable** |
| phase modes of the two active blocks | 4 | $0$ | soft (Section 2.1) |
| gauge ($w_i$ DC; $u_i$ DC $-$ $v_i$ DC) | 4 | $-1$ (exactly $-\mu$ at all $r$) | gauge |
| bias $u_i$ DC $+$ $v_i$ DC | 2 | $-1$ | longitudinal (DC) |
| inactive blocks (neuron $i$ towards the other class) | 12 | $-1$ | **transverse frequency mixing, stable** |
| amplitude imbalance in active blocks | 4 | $-2$ (two of them exactly $-2\mu$ at all $r$) | longitudinal |
| phase mismatch $\arg U+\arg V-\arg W$ | 2 | $-3$ | longitudinal |

Numerically, at pure Case S and Case D points with $r=0.02$ the multiset of $J_\perp/(\lambda_0r^2)$ is $\lbrace1,0^4,(-1)^{18},(-2)^4,(-3)^2\rbrace$ to six digits. **[CHECK]**

### 2.3 Exact symmetry blocks at finite $r$

At a stationary point with isotropy group $\Sigma\subset\Gamma$, $J_\perp$ commutes with $\Sigma$ and splits into isotypic blocks **[PROVED]**.

* $S^\dagger$ (also $S^\star_a$, $S^\star_b$): $\Sigma=\langle\tau,g\rangle\cong\mathbb Z_2^2$, $g=D_{-1}\cdot\mathrm{swap}\cdot s_1s_2$. Tangent blocks of sizes $9\,(\tau{+},g{+})$, $10\,(\tau{+},g{-})$, $5\,(\tau{-},g{+})$, $5\,(\tau{-},g{-})$. Each block contains one gauge eigenvalue $-\mu$; the two $\tau{+}$ blocks contain $-2\mu$. The remaining factors have degrees $7, 8, 4, 4$.
* $D^\star$: $\Sigma=\langle\tau\rangle\times\langle h\rangle\cong\mathbb Z_2\times\mathbb Z_4$, $h=D_2\cdot\mathrm{swap}\cdot s_1$. Blocks: $(\tau{+},h{=}1)$ size 4, $(\tau{+},h{=}{-1})$ size 5, $(\tau{+},h{=}\pm i)$ complex $5\times5$ (every eigenvalue doubly degenerate), $(\tau{-},h{=}1)$ size 2, $(\tau{-},h{=}{-1})$ size 2, $(\tau{-},h{=}\pm i)$ complex $3\times3$ (doubly degenerate). After removing the exact eigenvalues $-\mu,-2\mu$ the factors have degrees $2,3,5,2,2,2$.

The matrix entries are the explicit softmax-weighted sums of Section 1.1 evaluated at a point $q(r)$ that is itself defined by a transcendental equation, so at finite $r$ closed forms exist only in this sense: exact eigenvalues $-\mu,-2\mu$, exact block degrees, and roots of polynomials of the stated degrees in those sums. Exact rational closed forms exist for the $r\to0$ coefficients (Sections 2.2, 3.1, 3.2).

## 3. Eigenvalues

### 3.1 Stationarity defect of the pure directions and forced impurity [PROVED at leading order, CHECK]

At a pure Case S torus point (amplitudes $1/\sqrt6$), the $[\rho_2]$-component of $\nabla_{u_i}L_0(rq)$ has norm

$$
\frac{r^5}{4500\sqrt6}\,\bigl|1+\cos(\Delta\chi)\,e^{2i(\varphi_j-\varphi_i)}\bigr| + O(r^8)
$$

(same for $v_i$ with $\psi$). It comes from the term $u_iu_j^2$ in $\partial F_6/\partial u_i$: $\cos^3$ produces the harmonic $3\equiv-2 \pmod 5$. In Case D the same alias gives $r^5/(4500\sqrt6)$ on each of $u_1,v_1$ (towards $[\rho_2]$) and $u_2,v_2$ (towards $[\rho_1]$, since $3\cdot2\equiv1$), and in addition the variance term pushes each readout along the other: $\nabla_{w_1}L_0\ni(r^5/1125)\,w_2$ and symmetrically.

| pure point | total defect $\Vert P_{q^\perp}\nabla L_0(rq)\Vert$ | predicted | measured at $r=0.02$ |
| --- | --- | --- | --- |
| Case S, class A ($\Delta\chi=\pi$, $\Delta\varphi=\Delta\psi=\pm\pi/2$) | $r^5/(1125\sqrt6)$ | $3.62887369301\times10^{-4}\,r^5$ | $3.62887369301\times10^{-4}\,r^5$ |
| Case D | $r^5/\sqrt{3375000}$ | $5.44331053952\times10^{-4}\,r^5$ | $5.44330889982\times10^{-4}\,r^5$ |
| Case S, class I (identical) | $r^5/(1125\sqrt6)$ | same | $3.6288737\times10^{-4}\,r^5$ |
| Case S, classes B and C | leading coefficient vanishes | $O(r^8)$ | $1.3251\times10^{-5}\,r^8$ (B), $2.2084\times10^{-5}\,r^8$ (C) |

Because the transverse block has eigenvalue $-\lambda_0r^2$, the stationary branch is displaced by $r^3\,(\text{defect coefficient})/\lambda_0$ into the other class. Energy fraction of each neuron on the minority class: **$r^6/20250$ (Case S, class A)** and **$r^6/9000$ (Case D)**, plus $O(r^9)$. Measured: $20250\cdot\text{impurity}/r^6=0.99999704$ at $r=0.05$ ($S^\dagger$); $9000\cdot\text{impurity}/r^6=0.99999142$ at $r=0.05$ ($D^\star$).

Minimum over the whole pure manifold (DC bias allowed, trivial cone excluded) of $\sin\angle(\nabla L_0(rq),q)$, 66 starts per entry, float64 **[CHECK]**:

| $r$ | 0.5 | 1 | 2 | 3 | 5 | 8 | 12 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Case S | $4.0\times10^{-6}$ | $2.5\times10^{-4}$ | $1.3\times10^{-2}$ | $6.4\times10^{-2}$ | $0.12$ | $0.13$ | $0.13$ |
| Case D | $1.2\times10^{-3}$ | $9.0\times10^{-3}$ | $3.1\times10^{-2}$ | $6.4\times10^{-2}$ | $5.4\times10^{-2}$ | $0.10$ | $0.13$ |

### 3.2 Order $r^5$: the four relative-phase classes of Case S [PROVED]

On the Case S torus, with $x=\Delta\chi=\Delta\varphi+\Delta\psi$ and $y=\Delta\varphi-\Delta\psi$,

$$
F_6\big|_{\text{torus}}=\frac1{6750}\,\Phi(x,y),\qquad\Phi=\frac94+\Bigl(1+\frac12\cos y\Bigr)\Bigl(\cos x+\frac12\cos^2x\Bigr).
$$

Critical points: $(x,y)\in\lbrace0,\pi\rbrace^2$. By first-order degenerate perturbation theory the soft eigenvalues are $\lambda_y=-\frac{4}{1125}\Phi_{yy}\,r^5$ and $\lambda_x=-\frac{4}{3375}\Phi_{xx}\,r^5$:

| class | $(x,y)$ | configuration | $\lambda_x/r^5$ | $\lambda_y/r^5$ | census at $r=1$ (float64) |
| --- | --- | --- | --- | --- | --- |
| A | $(\pi,0)$ | $w_2=-w_1$, inputs in quadrature | $0$ (lifted at $r^8$) | $-1/1125$ | $-9.04\times10^{-4}$ |
| B | $(\pi,\pi)$ | $u_2=-u_1,v_2=v_1,w_2=-w_1$, so $f=4u_1v_1w_1$ | $0$ (lifted at $r^8$) | $+1/1125$ | $+9.04\times10^{-4}$ |
| C | $(0,\pi)$ | $w_2=w_1$, $\Delta\varphi=-\Delta\psi=\pi/2$ | $+4/3375$ | $-1/375$ | $+1.190\times10^{-3}$ |
| I | $(0,0)$ | identical neurons | $+4/1125$ | $+1/375$ | $+3.538\times10^{-3},+2.647\times10^{-3}$; norm ratio $=+\mu$ exactly |

High-precision check for class A: $1125\,\lambda_y/r^5=-1.0000020$ at $r=0.05$ on $S^\dagger$. Class A is the only class without an $O(r^5)$ instability. Inside it the quartic degeneracy in $x$ is split at higher order into nearby branches; three of them lie in $\mathrm{Fix}\langle\tau,g\rangle$: $S^\star_a$ (one soft mode unstable), $S^\star_b$ and $S^\dagger$ (all soft modes stable). **[CHECK]**

Order $r^8$ soft eigenvalues (measured): $S^\dagger$ $x$-mode $-1.53\times10^{-5}\,r^8$; $D^\star$: $-1.1954\times10^{-5}\,r^8$ (×2) and $-2.2313\times10^{-5}\,r^8$ (×2). Common-phase modes of $S^\dagger$: $-1.5\times10^{-9}$ and $-1.0\times10^{-8}$ at $r=1$, scaling as $r^{14}$.

Census at $r=1$ (Newton from random torus phases, float64): Case S, 23 spectrally distinct classes (2 with one positive eigenvalue: $S^\dagger$ and $S^\star_b$; 5 with two; 8 with three; 6 with four; 2 with five); Case D, 9 classes (exactly one, $D^\star$, with one positive eigenvalue). Every class has the norm-ratio instability. **[CHECK]**

### 3.3 Spectra at $r=1,2,5$ (eleven significant digits; 30 digits in `o59_spec_points.json`) [CHECK]

**$S^\dagger$**, sectors $(\tau,g)$:

| | $r=1$, $\mu=0.050318239679$ | $r=2$, $\mu=0.16734091061$ | $r=5$, $\mu=0.19553839283$ |
| --- | --- | --- | --- |
| positive eigenvalues | 1 | 0 | 0 |
| $(+,+)$ | $-1.4857759231\times10^{-5}$, $-0.049986814054$, $-\mu$, $-0.05125261778$, $-0.052515613126$, $-0.053055936816$, $-0.056065830087$, $-2\mu$, $-0.15362429865$ | $-0.0030601276011$, $-0.16475806122$, $-\mu$, $-0.19734399978$, $-0.23381204133$, $-0.25649736894$, $-2\mu$, $-0.34624557755$, $-0.58709992983$ | $-\mu$, $-0.21683767469$, $-2\mu$, $-0.60369462725$, $-0.76222479536$, $-1.1466435084$, $-3.3492585673$, $-6.3509814641$, $-9.8831942853$ |
| $(+,-)$ | $\mathbf{+0.04232301152}$ (norm ratio), $-1.4817511427\times10^{-9}$, $-0.049989171673$, $-\mu$, $-0.051209320822$, $-0.052444816898$, $-0.053055669703$, $-0.055840446616$, $-2\mu$, $-0.15494970141$ | $-1.0557237388\times10^{-5}$, $-0.077211868547$ (norm ratio), $-0.16424929482$, $-\mu$, $-0.19516435124$, $-0.23119953062$, $-0.2571431983$, $-0.32579108238$, $-2\mu$, $-0.62695560185$ | $-\mu$, $-0.25236183$, $-2\mu$, $-0.51117058695$, $-1.0186236616$, $-1.4793115865$, $-2.6747994992$, $-3.1308572331$, $-5.5717559211$, $-10.17418018$ |
| $(-,+)$ | $-9.0376057198\times10^{-4}$, $-\mu$, $-0.051977341877$, $-0.05218994099$, $-0.10241498757$ | $-0.03114199573$, $-\mu$, $-0.20868678187$, $-0.22913419221$, $-0.39315083501$ | $-\mu$, $-0.5264844712$, $-0.72752933976$, $-2.0950101877$, $-2.4470356849$ |
| $(-,-)$ | $-1.0014994573\times10^{-8}$, $-\mu$, $-0.052054536769$, $-0.052172194307$, $-0.10151752439$ | $-4.9816314051\times10^{-5}$, $-\mu$, $-0.22124259916$, $-0.22941060973$, $-0.36114272123$ | $-\mu$, $-0.38897724819$, $-0.4989958139$, $-1.0906969901$, $-1.6653022856$ |
| minority-class energy | $4.82\times10^{-5}$ | $2.54\times10^{-3}$ | $3.39\times10^{-2}$ |
| $L_0$, correct pairs | $1.59244557$, 10/25 | $1.48521013$, 10/25 | $0.83424039$, 21/25 |

**$D^\star$**, sectors $(\tau,h)$; eigenvalues in the $h=\pm i$ sectors are doubly degenerate and listed once:

| | $r=1$, $\mu=0.049688686098$ | $r=2$, $\mu=0.15241732042$ | $r=5$, $\mu=0.0087356801788$ |
| --- | --- | --- | --- |
| positive eigenvalues | 1 | 0 | 2 |
| $(+,1)$ | $-\mu$, $-0.051573065571$, $-0.053263584955$, $-2\mu$ | $-\mu$, $-0.19913199731$, $-0.26006727785$, $-2\mu$ | $-\mu$, $-2\mu$, $-0.049588526285$, $-5.7029192773$ |
| $(+,-1)$ | $\mathbf{+0.043592180581}$ (norm ratio), $-\mu$, $-0.051613193339$, $-0.053014996645$, $-2\mu$ | $-0.038459655567$ (norm ratio), $-\mu$, $-0.21207742717$, $-0.2280748796$, $-2\mu$ | $-0.0042857277134$, $-\mu$, $-2\mu$, $-0.041857368413$, $-12.244259842$ |
| $(+,\pm i)$ ×2 | $-2.0324936365\times10^{-5}$, $-0.050558065008$, $-0.051809929148$, $-0.055718567234$, $-0.15493004943$ | $-0.0023603017298$, $-0.17745550652$, $-0.22990685049$, $-0.3259251205$, $-0.62378177264$ | $-0.49387714759$, $-1.5614769556$, $-3.2491327059$, $-7.2201847244$, $-12.904623191$ |
| $(-,1)$ | $-0.051486726541$, $-0.10195216169$ | $-0.2122738599$, $-0.37444083437$ | $-1.0026180505$, $-2.0169894377$ |
| $(-,-1)$ | $-0.05149116083$, $-0.10194772741$ | $-0.21437849345$, $-0.37233620082$ | $-1.0315660506$, $-1.9880414375$ |
| $(-,\pm i)$ ×2 | $-1.2419928268\times10^{-5}$, $-\mu$, $-0.05317662202$ | $-0.0031505880521$, $-\mu$, $-0.25189485313$ | $\mathbf{+0.13820590188}$, $-\mu$, $-2.5333406577$ |
| minority-class energy | $1.04\times10^{-4}$ | $4.18\times10^{-3}$ | $2.49\times10^{-2}$ |
| $L_0$; signs of the 25 margins | $1.59255250$; 0 positive, 17 exact ties, 8 negative | $1.49073012$; 0 / 17 / 8 | $1.19419529$; 0 / 17 / 8 |

Destabilising eigenvectors: at $r=1$ the norm-ratio vector (overlap $1.000$ with $(\hat n_1,-\hat n_2)/\sqrt2$) in both families. At $r=5$ on $D^\star$ a doubly degenerate pair in the $\tau$-odd sector, i.e. directions that break $u_i=v_i$, with weight $0.78$ on the active blocks and $0.22$ on the transverse blocks.

### 3.4 Thresholds along the branches (float64 bisection / arclength continuation) [CHECK]

| branch | event | $r$ |
| --- | --- | --- |
| $S^\dagger$ | norm-ratio eigenvalue changes sign; stable for all larger $r$ (followed to $r=29.14$) | $1.784243564$ |
| $S^\dagger$ | min margin becomes positive (25/25 correct) | $7.008440$ |
| $S^\star_b$ | stable window | $(1.784273961,\,2.734326682)$ |
| $S^\star_a$, $S^\star_b$ | annihilate in a fold | $3.310459$ |
| $D^\star$ | norm-ratio eigenvalue changes sign | $1.869769891$ |
| $D^\star$ | $\tau$-odd doublet crosses zero ($0\to2\to0\to2$ positive eigenvalues) | $2.957618298$, $3.563255247$, $3.937816938$ |
| $D^\star$ | $\mu\to0^+$, $L_0\to1.190776$, min margin $\to0^-$; branch followed to $r=8.94$ | plateau |
| #27 branch | stable for larger $r$ | $5.4866$ |
| #27 branch | fold (no stationary point of this class below) | $4.70301$ |

## 4. Which assignments can attract an open set

### 4.1 Exactly pure stationary directions: the trivial cone [PROVED]

$\mathcal T=\lbrace\theta: w_i\in\mathbb R\mathbf 1,\ \hat u_i(k)\hat v_i(k)=0\ \forall k\ne0,\ i=1,2\rbrace$ consists of critical points of $L_0$ with $L_0=\log5$: the logits are constant in $c$, $p$ is uniform, $\nabla_{u_i}L_0=\nabla_{v_i}L_0=0$ because $\sum_ce=0$, and $\nabla_{w_i}L_0=-\frac2{25}\,u_i^\circ\ast v_i^\circ$. Members such as $u_i\in[\rho_{k_i}]$, $v_i=0$, $w_i=0$ are exactly pure, for each of the four assignments $(k_1,k_2)$; every ray in $\mathcal T$ is stationary at every $r$ with $\mu\equiv0$. They are strict saddles: on the plane spanned by the $[\rho_{k_i}]$-components of $(v_i,w_i)$ the Hessian is $\begin{pmatrix}0&C\\C^{\top}&D\end{pmatrix}$ with $C=-\kappa_0\Vert u_i\Vert\cdot(\text{orthogonal }2\times2)\ne0$. With one active neuron, $D=\frac{3}{250}\Vert u_i\Vert^4I$ and the negative eigenvalue is $\frac{3\rho^4}{500}-\sqrt{\frac{9\rho^8}{250000}+\frac{2\rho^2}{125}}$, $\rho=\Vert u_i\Vert$ (double). The unstable direction is longitudinal (growing $v_i$ and $w_i$ in the class of $u_i$), not transverse. Check: at $u_1\in[\rho_1]$, $u_2\in[\rho_2]$, $v=w=0$, $|\theta|=1$: $|\nabla L_0|=2\times10^{-18}$, four negative Hessian eigenvalues, the lowest $-0.098986$.

### 4.2 Pure readouts cannot separate [PROVED]

**Lemma.** If each centred readout $w_i^\circ$ lies in a single frequency class (the same or different for $i=1,2$), then $\gamma(\theta)\le0$ for all $u_1,v_1,u_2,v_2$.

*Proof.* For fixed $(a,b)$ the logit vector is $g_1w_1+g_2w_2$ with $g_i=(u_i(a)+v_i(b))^2\ge0$; constants in $w_i$ do not change margins. Put $P_c=(w_1^\circ(c),w_2^\circ(c))\in\mathbb R^2$. A positive margin requires every $P_c$ to be the strict maximiser of $\langle g,\cdot\rangle$ over $\lbrace P_0,\dots,P_4\rbrace$ for some $g$ in the closed quadrant $Q$, since every class occurs as $a+b$.

*Step 1.* If $P,P'$ are strict maximisers for $g,g'\in Q$ and $d=P-P'$, then $\langle g,d\rangle>0>\langle g',d\rangle$, which forces $d_xd_y<0$. So the five points are totally ordered with $x$ decreasing exactly when $y$ increases.

*Step 2 (different classes).* The decreasing order of $c\mapsto\cos(2\pi c/5+\chi)$ is a zigzag $(c_0,c_0-\sigma,c_0+\sigma,c_0-2\sigma,c_0+2\sigma)$, $\sigma=\pm1$; its first step, and the first step of its reverse, is $\pm1 \bmod 5$. For frequency 2 the order is the image of a zigzag under $c\mapsto3c$, namely $(m,m+2\sigma',m-2\sigma',m-\sigma',m+\sigma')$, whose first step, and that of its reverse, is $\pm2\bmod5$. By Step 1 the $x$-order must equal the reversed $y$-order up to the signs of the amplitudes, which only reverse orders. Impossible. (Vanishing amplitudes or ties violate Step 1 directly.)

*Step 3 (same class).* $P_c=M(\cos\frac{2\pi kc}5,\sin\frac{2\pi kc}5)^{\top}$. If $\det M=0$ the points are collinear and at most two can be strict maximisers. Otherwise they are the vertices of an affinely regular convex pentagon. The five open normal cones are disjoint arcs covering the circle, and all five must meet the $90^\circ$ arc $Q$, so three consecutive ones lie inside $Q$: three consecutive exterior angles sum to less than $90^\circ$. The other two vertices $A,B$ are adjacent and their exterior angles sum to more than $270^\circ$, so both interior angles are acute. In a regular pentagon $ABCDE$ the diagonal $CE$ is parallel to $AB$ with $|CE|=\frac{1+\sqrt5}2|AB|$, and affine maps preserve this. But with acute angles at $A$ and $B$ every chord of the pentagon parallel to $AB$ is shorter than $AB$. Contradiction. $\blacksquare$

Brute-force check: over a $360\times360$ grid of readout phases, at most 4 (Case S) and 3 (Case D) classes can win for some $g\in Q$. **[CHECK]**

**Corollary [PROVED, given Lyu–Li (2020)].** Along any trajectory with $L_0\to0$ the normalised margin is eventually bounded below by a positive constant, so every limit point of $\theta/\Vert\theta\Vert$ has $\gamma>0$ and, by the Lemma, at least one centred readout mixing both classes. No such trajectory converges to an exactly pure direction of any of the four ordered assignments.

### 4.3 Frozen-$r$ directional stability [CHECK]

* $r\lesssim1.78$: every Case S and Case D stationary direction is a saddle through the norm-ratio mode (the larger neuron grows faster, $\dot\rho_i\propto\rho_i^2$). No transverse instability.
* Case S: $S^\dagger$ is linearly stable for all $r>1.784244$; $S^\star_b$ for $1.784274<r<2.734327$.
* Case D: $D^\star$ is linearly stable for $1.869770<r<2.957618$ and $3.563255<r<3.937817$, and has two unstable ($\tau$-odd) directions for $r>3.937817$.
* Dead-neuron directions $(n,0)$ are stable in the dead block whenever $\mu>0$ (Section 1.3); a dead neuron is pure for no class by the A5 convention.

In every case the stable objects are nearly pure, not pure (Section 3.3), and $\mu>0$ on them, so in the true flow $r$ moves through these windows.

### 4.4 $r=\infty$: the limit of $S^\dagger$ is a strict local margin maximiser [CHECK; open-set attraction HEURISTIC]

$S^\dagger$ converges to a KKT point $q_{S^\dagger}$ of $\max_{S^{29}}\gamma$ (60-digit Newton on the KKT system, residual $9\times10^{-63}$):

$$
\gamma=0.000840346229502987517170018\ldots,\qquad[\rho_1]\text{-energy of each neuron}=0.966922729943651797367365868\ldots
$$

18 active constraints, all multipliers positive (smallest $1.6546\times10^{-5}$), smallest inactive slack $1.49\times10^{-3}$; the active gradients pin 17 of 29 tangent dimensions and the Lagrangian Hessian on the 12-dimensional critical subspace has eigenvalues $3\gamma\cdot\lbrace-1^{(4)},-2^{(2)},-4.559,-4.895,-8.125,-15.42,-18.41,-31.65\rbrace$ (float64). So $q_{S^\dagger}$ is a strict local maximiser of the Euclidean-normalised margin, with impurity $\delta=0.03308$. Not interval-certified. That a neighbourhood cone of large-norm initialisations converges to it is the local-convergence argument used in issue #27 **[HEURISTIC]**, supported by 27 of 200 Gaussian initialisations whose endpoint at $t=10^4$ polishes to this point (Section 4.5).

Reduced coordinates of $q_{S^\dagger}$ (same symmetry as $S^\dagger$, Section 5): $u_1=(0.014334391255,\ 0.263080422856,\ -0.311262458537,\ -0.018384174767,\ 0.005252335458)$, $w_1=(0,\ -0.022528099877,\ -0.387769569800,\ 0.112153468729,\ -0.056705480968)$.

No Case D analogue: along the whole $D^\star$ branch 17 of the 25 margins are exactly tied at $0$ by symmetry and 8 are negative, and the branch runs into the plateau $L_0\to1.1908$.

### 4.5 Gradient flow from $N(0,I)$ [CHECK, float64 ODE, finite horizon]

200 seeds, LSODA with analytic Jacobian, $T=10^4$.

* 99 runs separate (25/25 correct, $L_0\sim10^{-4}$, $r\approx21$–$32$). All 99 have both neurons mostly on the same class (57 on $[\rho_1]$, 42 on $[\rho_2]$); none has one neuron per class. Polishing the endpoints to margin KKT points gives 21 distinct local maximisers; the most frequent are $q_{S^\dagger}$ (27 runs, energies $0.966923/0.966923$), a maximiser with energies $0.923662/0.942189$ and $\gamma=7.836\times10^{-4}$ (24 runs), and the issue #27 point (14 runs, $0.902055/0.902055$). The largest margin seen is $\gamma=1.0192\times10^{-3}$ (energies $0.922673$, one run). Majority-class energies range from $0.744$ to $0.967$.
* 101 runs do not separate by $T=10^4$ (19 both $[\rho_1]$, 26 both $[\rho_2]$, 56 one each). Sixteen of them continued to $T=10^5$ (five to $10^6$) with BDF: none separates; $r$ keeps growing polynomially ($57$–$231$) and $25L_0/\ln2$ drifts towards integers ($10.996$, $4.04$, $7.06$, $12.4$, $15.8$, $22.6$, …), i.e. tie plateaus as in Section 1.5. Their ultimate fate is not determined here.

### 4.6 Cross-check with issue #27

* Independent reproduction: $[\rho_1]$-energy of each neuron $0.9020547103022358638971602762\ldots$ (issue: $0.9020547103\ldots$), $\gamma=0.000848480999419350370679732\ldots$, 18 active constraints, multipliers positive. **[CHECK]**
* Its isotropy is $\langle\tau',D_{-1}\cdot\mathrm{swap}\rangle$ up to conjugation by a shift, without the sign flips of $S^\dagger$, so it lies in a different symmetry class.
* Following its frozen-$r$ stationary branch downwards: stable for $r>5.4866$, one unstable direction below, fold at $r=4.70301$; the partner branch returns to large $r$ as a non-separating tie branch ($L_0\to0.526$). The branch does not reach $r\to0$ and so does not emanate from any pure family. The two other maximisers examined behave the same way (folds at $r=6.013$ and $7.283$). **[CHECK]**
* On $S^\dagger$ the transverse block is stable at every radius. There is no instability of Case S pointing towards mixed frequency; the impurity grows smoothly as a forced response, from $r^6/20250$ to $3.308\%$.

So the expectation in the task statement that Case S might be transversely unstable towards the #27 mode is not borne out. Case S and the #27 point are two different attractors at infinity, both impure.

### 4.7 Verdict for the four ordered assignments

| | exact pure direction | frozen $r$ | $r=\infty$ / true flow |
| --- | --- | --- | --- |
| $([1],[1])$, $([2],[2])$ | stationary only in $\mathcal T$ (saddle) and as $r\to0^+$ limit | saddle for $r<1.784$; $S^\dagger$ stable for $r>1.784$ | exact purity impossible when $L_0\to0$ **[PROVED]**; open set attracted at $\delta\ge0.0331$ **[CHECK/HEURISTIC]** |
| $([1],[2])$, $([2],[1])$ | same | saddle except $D^\star$ windows $(1.870,2.958)\cup(3.563,3.938)$ | exact purity impossible when $L_0\to0$ **[PROVED]**; no separating attractor found, 0/99 **[CHECK]** |

## 5. Verification specification

Files (this folder):

* `o59_spec_points.json`: ten points ($S^\dagger$ at $r=1,2,5$; $S^\star_a$, $S^\star_b$ at $r=1,2$; $D^\star$ at $r=1,2,5$). For each: $q_0$ as 30 decimal strings (17 significant digits, Fourier coordinates in the order $u_1,v_1,w_1,u_2,v_2,w_2$ × $(e_0,c_1,s_1,c_2,s_2)$), $\mu$, $L_0$, the 29 eigenvalues of $J_\perp(q_0;r)$ to 30 digits, the count of positive eigenvalues, and the eigenvalues at the unrounded stationary point.
* `verify_o59_spec.py`: depends only on `mpmath`; recomputes $\nabla L_0$ and $H$ by central differences of the bare loss in 90-digit arithmetic and compares. Output of the run on 20 Dec 2026: all ten points PASS, $\max|\text{eig}-\text{spec}|\le5\times10^{-29}$, $|\mu-\text{spec}|\le5\times10^{-31}$, four eigenvalues equal to $-\mu$ at every point, residuals $2.5\times10^{-19}$ to $1.2\times10^{-17}$ (from rounding $q_0$ to 17 digits).
* `o59_core.py`, `o59_mp.py`: analytic gradient/Hessian, float64 and mpmath.
* `o59_kkt_points.json`: $q_{S^\dagger}$ and the #27 point to 40 digits with active sets and multipliers.
* `o59_results_summary.json`: thresholds, the $r=1$ census, flow clusters, sector spectra.

Definition used: $q_0$ = the decimal vector normalised to unit length; $\mu=-\langle\nabla L_0(rq_0),q_0\rangle$; $J_\perp(q_0;r)=-(rQ^{\top}H(rq_0)Q+\mu I_{29})$ for any orthonormal basis $Q$ of $q_0^\perp$.

Reduced coordinates. $S^\dagger$: free $u_1=(e_0,c_1,s_1,c_2,s_2)$ and $w_1=(c_1,s_1,c_2,s_2)$; then $v_1=u_1$, $w_1.e_0=0$, $u_2=v_2=(-,-,+,-,+)\cdot u_1$ componentwise, $w_2=(+,+,-,+,-)\cdot w_1$.

| $r$ | $u_1$ | $w_1$ |
| --- | --- | --- |
| 1 | $-4.9669811127006225\times10^{-5}$, $0.28193751336418295$, $-0.29523864802508315$, $0.0025056106975861783$, $-0.0024011216026880688$ | $-0.018326769141140436$, $-0.40783669979598878$, $1.4406964558082649\times10^{-4}$, $-4.1748865335148915\times10^{-5}$ |
| 2 | $-0.0014329263373341103$, $0.26939768504754888$, $-0.30574357684650047$, $0.017985762988929591$, $-0.016937479936938902$ | $-0.041914024867067721$, $-0.40603059128958711$, $0.0063382188170348446$, $-0.0029777685210824207$ |
| 5 | $0.011294869531141892$, $0.24110818656744594$, $-0.32523573189755756$, $0.038111695129429842$, $-0.034280495190709817$ | $-0.033042538432584378$, $-0.39227178852004324$, $0.094176605796072753$, $-0.053183344879909916$ |

$D^\star$: free $x=u_1.s_1$, $y=u_1.s_2$, $z=w_1.c_1$, $z'=w_1.c_2$; then $v_i=u_i$, $u_2.s_1=-y$, $u_2.s_2=x$, $w_2.c_1=z'$, $w_2.c_2=z$, all other coordinates $0$.

| $r$ | $x$ | $y$ | $z$ | $z'$ |
| --- | --- | --- | --- | --- |
| 1 | $0.40824429415622896$ | $-0.0018063652867200863$ | $-0.40819274360281912$ | $0.0067342955585449689$ |
| 2 | $0.40795864948792520$ | $-0.015375531686899622$ | $-0.40625984782494623$ | $0.040244287941497929$ |
| 5 | $0.40090425919370657$ | $-0.077087233878327807$ | $-0.40758297111940009$ | $-0.023297817926770296$ |

Leading eigenvalues to 20 digits (full lists in the JSON):

| point | $\mu$ | largest eigenvalues of $J_\perp$ |
| --- | --- | --- |
| $S^\dagger$, $r=1$ | $0.050318239678692982457$ | $+0.042323011520331877870$, $-1.4817511741237573562\times10^{-9}$, $-1.0014994601386201702\times10^{-8}$, $-1.4857759230584853721\times10^{-5}$, $-9.0376057198062824855\times10^{-4}$ |
| $S^\dagger$, $r=2$ | $0.16734091061175594056$ | $-1.0557237388\times10^{-5}$, $-4.98163140512\times10^{-5}$, $-0.00306012760107$ |
| $S^\dagger$, $r=5$ | $0.19553839283499521217$ | $-\mu$ (×4), $-0.21683767469$ |
| $D^\star$, $r=1$ | $0.049688686098070001286$ | $+0.0435921805811$, $-1.24199282682\times10^{-5}$ (×2), $-2.0324936365\times10^{-5}$ (×2) |
| $D^\star$, $r=2$ | $0.15241732042330511161$ | $-0.00236030172976$ (×2), $-0.00315058805213$ (×2) |
| $D^\star$, $r=5$ | $0.0087356801787521049043$ | $+0.138205901884$ (×2), $-0.00428572771337$, $-\mu$ (×4) |

Additional exact predictions an independent script can test: (i) four eigenvalues equal $-\mu$ and two equal $-2\mu$ at every point; (ii) as $r\to0$ on $S^\dagger$ and $D^\star$: $\mu/r^2\to\lambda_0$, top eigenvalue$/r^2\to\lambda_0$, minority energy$\cdot20250/r^6\to1$ ($S$) and $\cdot9000/r^6\to1$ ($D$), and on $S^\dagger$ the fifth eigenvalue$\cdot1125/r^5\to-1$.

## 6. Caveats and what is not done

* Thresholds, the census, the continuation and the gradient-flow statistics are float64. Only the ten spec points, the small-$r$ limits and the two KKT points were recomputed at 50–90 digits. Nothing is interval-certified.
* Only the least-unstable member of each family was continued in $r$. Other members were classified at $r=1$ only.
* Non-existence of exactly pure stationary directions at finite $r$ is proved only to leading order in $r$ on the surrogate tori; globally it rests on the multistart search.
* The fate of the roughly 50% of Gaussian initialisations that do not separate by $t=10^4$ is open; it bears on parts (ii) and (iii) of MAIS-O59, not on part (i).
* The Corollary in 4.2 cites Lyu–Li (2020) for multiclass cross-entropy; the open-set statement in 4.4 relies on the same local-convergence argument as issue #27 and has not been written out.

## Sources

MAIS-O59 and MAIS-A5 in the fork `NicolaBernini/MAIS` at `1cb9f00`; upstream issue Math-for-AI-Safety/MAIS #27 (read 19 Dec 2026, no comments; no other open or closed issue mentions O59); K. Lyu and J. Li, *Gradient descent maximizes the margin of homogeneous neural networks*, ICLR 2020 (as cited in MAIS-A5). All numbers quoted come from the runs recorded in this folder's scripts and the session notebook.

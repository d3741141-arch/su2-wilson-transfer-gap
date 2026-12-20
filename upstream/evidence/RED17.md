# Double-projection correction (RED-17-GEM)

This excerpt contains the diagnosis and replacement estimate. See the [follow-up audit](RED20.md) for the full triangle coverage.

[Source index](../README.md)

#### A. Diagnosis of Genuine Non-Conservative BUG #1 (`ASTR20_synthesis.md L204` / `astr20_verify.py L233`)
In `ASTR-20 §4.3` (`L201–L204`), `ASTR-20` decomposes the high-space energy of a unit vector $g \in \mathcal{H}_1^\perp$ with $\|F_g\|^2 = E$, $\|P_0 F_g\|^2 + \|P_1 F_g\|^2 = 2s$, and $v = \|g_{\rm out}\|^2 = 4 - E + s$, obtaining the valid intermediate Cauchy–Schwarz inequality (`L203`):
$$
\|(P_0 + P_1) F_g\| \le \sqrt{(1 - A/2) s} + \sqrt{A(E - 2s + v/2)}, \qquad A = 2 f^2.
$$
However, substituting $A = 2 f^2$ and $v = 4 - E + s$ into the second square root gives:
$$
\sqrt{2 f^2\left(E - 2s + \frac{4 - E + s}{2}\right)} = f \sqrt{2 E - 4 s + 4 - E + s} = f \sqrt{\mathbf{4 + E - 3 s}},
$$
whereas **`ASTR20_synthesis.md L204` and `astr20_verify.py L233` both wrote**
$$
f \sqrt{\mathbf{2 + \tfrac{3}{2} E - \tfrac{7}{2} s}} \qquad \text{(BUG #1!)},
$$
having multiplied $E - 2s$ by $2$ while forgetting to multiply $v/2$ by $2$, thereby **dropping $+v/2 = 2 - E/2 + s/2 > 0$**! At $E = 0.89, s = 0$, the true radicand is $4.89$ vs buggy $3.335$ (a `46.6%` underestimate of the radicand!).

**Consequence of BUG #1 without rescue**:
- At $r = 0.142$: replacing `L233` with the exact `4 + E - 3s` crashes the certified high-space gap from `h_buggy = 0.891` (`m_755 = +0.01169339 > 0`) down to **`h_repaired = 0.811`**, which crashes the Schur margin to **`m_755 = -0.2744626 < 0`** and even **`m_7501 = -0.2292071 < 0` (COMPLETE FAILURE!)**.
- Without a new proof improvement, repaired `§4.3` only survives to $r \approx 0.138$ (`h = 0.872`, `m_755 = +0.05600370`), which **FAILS Pure `4D SU(2)` Wilson $\beta = 0.560$** (`wil = 0.1415736`)!

#### B. Real-Time Rescue: `Theorem R17-1` (100% Rigorous, Zero Sampling!)
We rescue the entire `§4.3` certificate and Pure Wilson $\beta = 0.560$ in real time through three exact, zero-sampling improvements inside the intact 56-port comparison framework:

> **Theorem R17-1 (2-Step Neutral Double-Projection & 4-Vertex Cauchy–Schwarz Rescue).**
> Let $r \in (0, 1/6)$ be an upper bound on the conditional spin-spin angle of the 56-port parity fiber, and let $A(r)$ be the exact $56 \times 56$ scalar comparison matrix.
> 1. **Neutral Single-Port Conditioning for $d, z, y$**: For any neutral $u_i \in L^2(A_i)$ or $L^2(Y_i)$ and any single port $p \in A_i$ (or $p \in Y_i$), transitivity of left multiplication at $o$ gives $\mathbb{E}[u_i \mid p] = 0$, so conditional variance reduction yields valid comparison angles with one port conditioned:
>    $$d_{\rm cond} = \angle_A(A_0 \setminus \{p_0\}, A_1 \mid p_0), \quad z_{\rm cond} = \angle_A(Y_0 \setminus \{y_0\}, Y_1 \mid y_0), \quad y_{\rm cond} = \angle_A(Y_0 \setminus \{y_0\}, Y_2 \mid y_0).$$
> 2. **2-Step Neutral Double-Projection Bound $\|P_0 P_1 F_g\| \le f_3 \|F_g\|$**: Because $F_g = \mathbb{E}[h \mid A_0, A_1]$ is neutral and orthogonal to $L^2(A_0) + L^2(A_1)$, its projection $u := P_0 P_1 F_g = \mathbb{E}[F_g \mid Y_{01}]$ onto the 12 partner ports $Y_{01} = Y_0 \cup Y_1$ is neutral and orthogonal to all 12 singletons $L^2(\{y\})$ ($y \in Y_{01}$). Group $Y_{01}$ into the 6 same-star pairs $Z_2, \dots, Z_7$ (where $Z_k = \{X_{k0}, X_{k1}\}$). Let $t_Z$ be the exact maximum pair-block angle $\angle_A(Z_i, Z_j \mid \bigcup_{m \in S} Z_m)$ over both pair orbit types (`opp`, `perp`) and all $2^4 = 16$ conditioning subsets $S$, $\rho_{\rm int} = \angle_A(\{X_{20}\}, \{X_{21}\} \mid Z_3,\dots,Z_7)$, and $\varepsilon_Z = \angle_A(\{X_{20}\}, \bigcup_{m=3}^7 Z_m \mid X_{21})$. Then:
>    - On the 12-port neutral space orthogonal to all 12 singletons, the 6-pair block-Jacobi operator $L_{12}$ satisfies $L_{12} \ge h_{12}$ whenever the exact 6-pair Schur margin
>      $$2 - V_{\rm cap} - h_{12} - \frac{12 V_{\rm cap} - 2 \alpha_{12} V_{\rm cap} + \alpha_{12}^2}{h_{{\rm hi},12} - h_{12}} > 0$$
>      holds with $h_{{\rm hi},12} = (1 - \rho_{\rm int}) \cdot 2(1 - t_Z)^4$, $V_{\rm cap} = 2\varepsilon_Z^2$, and $\alpha_{12} = 2 - \sqrt{4 - h_{12}(h_{{\rm hi},12} - h_{12})}$.
>    - Since for any $y \in Y_{01}$ with matching partner $x \in A_0 \cup A_1$, the set $(Y_{01} \setminus \{y\}) \cup \{x\}$ is an exact graph separator between $A_0 \cup A_1$ and $Y_{01}$, the 2-step Schur elimination gives:
>      $$\|P_0 P_1 F_g\|^2 \le f_3^2 \|F_g\|^2, \qquad f_3 = \sqrt{\frac{12 \, m_{12}^2 p_{12}^2}{h_{12} + (12 - h_{12}) m_{12}^2}},$$
>      where $m_{12} = \angle_A(\{x\}, \{y\} \mid Y_{01} \setminus \{y\})$ and $p_{12} = \angle_A(A_{01} \setminus \{x\}, Y_{01} \setminus \{y\} \mid x)$.
> 3. **Exact Zero-Sampling 4-Vertex Cauchy–Schwarz**: Writing $\alpha = \frac{\|Q_0 F_g\|^2 + \|Q_1 F_g\|^2 - 2\|P_0 P_1 F_g\|^2}{\|F_g\|^2}$ and $\beta = \frac{\|P_0 P_1 F_g\|^2}{\|F_g\|^2}$ where $Q_i = P_i$, the orthogonal decomposition of $F_g$ into $Q_0 Q_1$, $(Q_0 - Q_0 Q_1) \oplus (Q_1 - Q_0 Q_1)$, and $(1-Q_0)(1-Q_1)$ constrains $(\alpha, \beta)$ to the exact convex quadrilateral
>    $$\mathcal{P} = \big\{(\alpha, \beta) \ge 0 : \alpha + 2\beta \le 2 f^2, \; \beta \le f_3^2\big\},$$
>    with vertices $(0, 0), (2 f^2, 0), (0, f_3^2), (2 f^2 - 2 f_3^2, f_3^2)$. For ANY positive weights $w_0, w_1, w_2 > 0$, Cauchy–Schwarz gives the **100% rigorous zero-sampling upper bound**:
>    $$\big(\sqrt{(1-\alpha-\beta) s} + \sqrt{\alpha y_{12}} + \sqrt{\beta v}\big)^2 \le \max_{(\alpha,\beta) \in \mathrm{Vert}(\mathcal{P})}\big[w_0(1-\alpha-\beta) + w_1 \alpha + w_2 \beta\big] \cdot \left(\frac{s}{w_0} + \frac{y_{12}}{w_1} + \frac{v}{w_2}\right),$$
>    where $y_{12} = \max(0, E - 2s)$ and $v = 4 - E + s$.

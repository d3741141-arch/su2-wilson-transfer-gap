# Full energy-triangle check (RED-20-GEM)

This excerpt records the follow-up verification of the corrected estimate and the complete two-dimensional domain check.

[Source index](../README.md)

### 2.2 First-Principles Audit of `Theorem R17-1` (All 3 Pieces Airtight)
We re-derived every step of `Theorem R17-1` from scratch without inspecting `red17_gem_verify.py`'s implementation:
1. **Left-multiplication transitivity & neutral single-port conditioning**: Left-translating the star center $g_o \mapsto h g_o$ moves the distinguished port $p = g_o g_u$ transitively across $SU(2)$ while preserving all neutral cross-ratios. Consequently $\mathbb{E}[u \mid p] \equiv 0$, so conditioning on the single port $p$ preserves zero mean and yields valid tighter operator-angle norms: at `r = 0.14131`, $z_{\rm cond} = 0.3093498$, $y_{\rm cond} = 0.3845645$, $d_{\rm cond} = 0.02269083$. Moreover, in the 8-star Schur margin
   $$M_8(g) = 1 - v_0 - g(1 + D) - \frac{v_0(1 + z + 6y) - 2\alpha(D + v_0) + \alpha^2(1 + D)}{h_* - g}$$
   with $\alpha = 1 - \sqrt{1 - g(h_* - g)}$, the identity $\alpha^2 - 2\alpha + g(h_* - g) = 0$ causes $D = 6c + d$ to cancel **identically** (`|M_8(D) - M_8(0)| <= 1.08e-113`), giving $M_8(0.751) = +0.005336132 > 0$ ($\gamma = 4g - 3 = 0.004 > 0$).
2. **12-partner-port 2-step neutral double-projection & 6-pair Schur**:
   - Let $Z_2, \dots, Z_7$ be the 6 disjoint 2-port blocks in $Y_{01}$. Exact 6-step block-Gram induction gives $h_{{\rm hi},12} = (1 - \rho_{\rm int})\cdot 2(1 - t_Z)^4 = 1.217893$ at `r = 0.14131`.
   - For the Schur quadratic form on the 6-pair sum with $\alpha_{12} = 2 - \sqrt{4 - g_{12}(h_{{\rm hi},12} - g_{12})}$, we checked two critical sign conditions: (i) $2\alpha_{12} = 0.0628675 < h_{{\rm hi},12} - g_{12} = 0.112893$ (strictly positive denominator / valid elimination of the off-diagonal Gram sum $C = \sum_{j\ne k}\langle f_j, f_k\rangle$), and (ii) the combined $V$-coefficient $-(1 + (12 - 2\alpha_{12})/(h_{{\rm hi},12} - g_{12}))$ is **unconditionally negative** since $\alpha_{12} \le 2 \implies 12 - 2\alpha_{12} \ge 8 > 0$. At $h_{12} = 1.105$, the Schur margin is $m_{12} = +0.00683410 > 0$.
   - Exact graph separation holds: removing $\{x\} \cup (Y_{01} \setminus \{y\})$ separates $\{y\}$ from $A_{01} \setminus \{x\}$ inside the 56-port fiber graph, so the 2-step neutral double-projection yields $f_3 = \sqrt{12 m_{12}^2 p_{12}^2 / (h_{12} + (12 - h_{12}) m_{12}^2)} = 0.1632382 \ll f = 0.3005513$.
3. **Sampling-free 4-vertex Cauchy–Schwarz & 4-pair high-space induction**: Re-derived the exact inequality $V\delta_0(1 + 2b + \delta_0/(1-a)) \le 3 h_0 \sum_{k=0}^3 \|F_k\|^2$ and verified that summing over all 4 vertices $k = 0,1,2,3$ eliminates the missing $v/2$ without any non-orthogonal projection or multiplicity error.

### 2.3 GENUINE VERIFIER GAP CAUGHT & PATCHED: Full 2D Triangle Certification
- **Gap found in `red17_gem_verify.py` (inherited from `astr20_verify.py`)**: `_find_high_h` verified the rescued high-space inequality `LHS(E, s) > RHS(E, s)` **only on the 1D boundary slice $E = h_*$** ($0 \le 2s \le h_*$), assuming monotonicity in $E$. However, $v = 4 - E + s$ inside the $\sqrt{\beta v}$ cross-term **increases** as $E$ decreases! Thus checking only $E = h_*$ does **not** rigorously certify $0 \le 2s \le E < h_*$.
- **Clean-room patch (`_certify_r17_full_2d_triangle`)**: Implemented adaptive 2D Arb box subdivision over the entire triangle $T(h_*) = \{(E, s) : 0 \le 2s \le E \le h_*\}$, computing rigorous interval lower bounds on $\text{LHS}(E, s) - \text{RHS}(E, s)$ across every sub-box:
  - At `r = 0.14131`, $h_* = 0.862$: **159 adaptive 2D boxes**, certified global minimum gap **`+0.000638881 > 0`** across the entire 2D triangle!
  - At `r = 0.14100`, $h_* = 0.868$: **193 adaptive 2D boxes**, $M_8(0.755) = +0.01108968 > 0$.

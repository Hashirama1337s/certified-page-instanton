# The Page instanton has exactly one unstable direction

**Moki & Julio (AI-assisted)** · version 1.0 (staged) · 2026

> **Status of this text.** The main result (Theorem 1) is a computer-assisted proof. Its inequality checks were run in
> rigorous ball arithmetic by two separately written programs (independence limits in Section 9), and the written proof was attacked by hostile referee seats of
> our own lab, who wrote their own code. **It has not been peer reviewed by humans.** Statements about what has or has
> not been published are search-floor statements with a date (Section 9). The other results in this package carry their
> own status words (Section 1).

## In plain words

A mountain pass is a point where the ground rises to both sides and falls away in front and behind. The falling
direction is what makes it a pass and not a valley floor, and a pass has exactly one of them.

In 1978 Don Page found a curved four-dimensional space, closed like a sphere but lumpier, that solves Einstein's
equations with a positive cosmological constant (the kind of constant that drives the accelerated expansion of our own
universe). In the quantum theory of such a universe one adds up contributions from all closed shapes, and Page's space
is one of the special shapes that matter in the sum: a balance point, or "saddle". The question is how many independent
ways the shape can be deformed so that it slides downhill. That number is not decoration. It fixes whether Page's
contribution to the sum is a positive number, a negative one, or an imaginary one.

Numerical work since 1983 said: one way down. Geometers proved: at least one. What was missing was a proof that there
is no second. A space can be bent in infinitely many ways, so "we looked and found only one" is not a proof.

This paper proves it. The count is exactly one. We split the infinitely many ways of bending into infinitely many
small boxes labelled by two spins. One inequality in closed form disposes of all boxes with spin 4 or more. That
leaves 68 boxes. A computer, using arithmetic in which every number carries a guaranteed error bar, proves that 67
of them contain nothing downhill and that the last one contains exactly two candidates. A sphere theorem from 1962
then unmasks one of the two as a mere relabelling of coordinates. One real downhill direction is left.

**Where the picture breaks.** The "landscape" is the space of all metrics on a 4-manifold, which is infinite
dimensional, and directions that only relabel points do not count. "Downhill" refers to a specific operator on
transverse-traceless perturbations (Section 2), not to height on a map.

The package also contains three smaller things found on the way: where a published equation for this problem went
wrong (two coefficient slips), a recipe that turns the symmetries of an Einstein space into exact vibration patterns,
and a map of where that recipe produces all patterns at its pitch and where it provably cannot.

## 1. Results and their status

| # | Result | Status word | Where |
|---|---|---|---|
| 1 | **Theorem 1.** The Page metric has exactly one negative transverse-traceless mode of $`\Delta_L-2\Lambda`$, in all sectors. It is simple and $`U(2)`$-invariant, and $`\mu_0/\Lambda\in(-33/20,\,-13/8)`$ | **PROVED (computer-assisted; finite arithmetic steps kernel-checked in Lean; interval certificates replayable)**; two independent certificates; refereed by our own referee seats; not human peer review | Sections 2 to 5 |
| 1a | Tight enclosure $`\mu_0/\Lambda\in[-1.6299009178729902,\,-1.6299009178729897]`$ | CERTIFIED by the second (blind) certificate only; consistent with the window of the first | Section 4.3 |
| 2 | The master equation printed in Hennigar-Kunduri-Sievers-Wang (arXiv:2412.19879), eqs. (3.4)-(3.10), differs from the correct one by two one-symbol edits; as printed it reproduces the published table, with the (3.9) edit alone it lands in the range quoted from Young (1983), and with both it gives our eigenvalue | Exact algebra REFEREED (independent derivation); eigenvalues are validated numerics, not interval-certified; who introduced which slip is UNDETERMINED | Section 6 |
| 3 | Killing-built eigentensors: $`H(Z)`$ is TT with $`\Delta_L H(Z)=2n\Lambda\,H(Z)`$ on every Einstein $`n`$-manifold with $`n-2`$ commuting Killing fields; Killing triples in dimension four; 16 exact $`8\Lambda`$ modes of the Page metric | PROVED by hand and machine-checked; two referee seats per theorem; one later hand proof (Proposition G1) not yet refereed; "the whole $`8\Lambda`$ level of Page" is a numerical count | Section 7.1 |
| 4 | Saturation map: the Killing-built tensors span the whole $`2n\Lambda`$ level on $`S^4`$, $`S^5`$, $`\mathbb{CP}^2`$ and exactly 30 of 90, 135 of 315, 540 of 1102 dimensions on $`S^2\times S^2`$, $`S^2\times S^3`$, $`S^3\times S^3`$ | PROOF DRAFT, one referee round (correct with fixes, applied in Section 7.2); blind replication of all six pairs; the sealed test is scored FAILED on one null item (our bar error) | Section 7.2 |
| 5 | On $`S^2\times S^2`$, adding the two factor area forms: one construction reaches 90 of 90, a blind all-generator build reaches 60 of 90 | **UNRESOLVED, unsealed.** Not claimed | Section 7.3 |

## 2. Setting

**The metric.** With $`x=\cos\chi\in[-1,1]`$ and left-invariant one-forms $`w_i`$ on $`SU(2)`$,
$`dw_i=\epsilon_{ijk}\,w_j\wedge w_k`$, the Page metric is (Page, arXiv:0912.4922, eqs. (12), (13), (26))

```math
g = F^2dx^2 + a_1^2\,w_1^2 + b^2\,(w_2^2+w_3^2),\qquad
F^2=\frac{K}{U(1-x^2)},\quad a_1^2=K\,U\,(1-x^2),\quad b^2=K\Big(\frac1\nu-\nu x^2\Big),
```

```math
K=\frac{3+3\nu^2}{3+\nu^2},\qquad U=1-\frac{2\nu^2(1-x^2)}{(3+\nu^2)(1-\nu^2x^2)},\qquad \nu^4+4\nu^3-6\nu^2+12\nu-3=0,\ \ \nu\in(0,1).
```

It lives on $`M=\mathbb{CP}^2\#\overline{\mathbb{CP}^2}`$ and satisfies $`\mathrm{Ric}=\Lambda g`$ with $`\Lambda=1`$ in
these units (all statements below are scale invariant). The level sets of $`\chi`$ are copies of $`SU(2)`$; at
$`\chi=0,\pi`$ the circle generated by $`w_1`$ collapses smoothly onto a 2-sphere (the two "bolts"). The isometry
group contains $`U(2)`$: left translations by $`SU(2)`$ and the rotation of $`(w_2,w_3)`$.

**The operator.** On symmetric 2-tensors, $`\Delta_Lh=\nabla^*\nabla h+\mathrm{Ric}\circ h+h\circ\mathrm{Ric}-2\mathring R h`$
with $`(\mathring Rh)_{ab}=R_{acbd}h^{cd}`$. On an Einstein metric,

```math
L := \Delta_L-2\Lambda=\nabla^*\nabla-2\mathring R .
```

A tensor is transverse-traceless (TT) if $`\mathrm{tr}\,h=0`$ and $`\mathrm{div}\,h=0`$. A **negative mode** is a TT
eigentensor of $`L`$ with eigenvalue $`\mu<0`$. This is the operator $`\Delta_2`$ of Shi and Turiaci at $`D=4`$
(arXiv:2504.00900, eq. (2.16)), twice the operator $`P`$ of Liu (Zenodo 23598158) and twice the operator $`L_g`$ of Li
and Sun (arXiv:2610.10425, Section 4); signs and counts agree in all three conventions.

## 3. Theorem 1

**Theorem 1 (computer-assisted).** Let $`(M,g)`$ be the Page metric on $`\mathbb{CP}^2\#\overline{\mathbb{CP}^2}`$,
$`\mathrm{Ric}=\Lambda g`$, $`\Lambda>0`$. Then $`L=\Delta_L-2\Lambda`$ on smooth TT tensors has **exactly one** negative
eigenvalue, counted with multiplicity. It is simple, its eigentensor is $`U(2)`$-invariant, and

```math
-\tfrac{33}{20} \;<\; \mu_0/\Lambda \;<\; -\tfrac{13}{8}.
```

**Addendum (second certificate).** $`\mu_0/\Lambda\in[-1.6299009178729902,\,-1.6299009178729897]`$.

The proof has four parts: a decomposition into cells (3.1), analytic lemmas (3.2), a list of inequalities proved by
computer (Section 4), and the assembly (3.3). The steps that are plain arithmetic on finitely many numbers are checked
in Lean (Section 4.5). The lab's full proof note, with every lemma written out, is
[proofs/PROOF-PAGE.md](proofs/PROOF-PAGE.md); this section follows it and marks every ingredient as PROVED here,
PROVED by computer, or CITED.

### 3.1 Cells

On the open dense set $`M^\circ=(0,\pi)\times SU(2)`$ the frame $`E_0=F^{-1}\partial_x`$, $`E_i=\xi_i/a_i`$ is orthonormal
and left-invariant. A trace-free tensor has 9 frame coefficients, functions on $`(0,\pi)\times SU(2)`$. Two commuting
isometric actions, left $`SU(2)`$ and the right circle generated by $`\xi_1`$, commute with $`L`$. By the Peter-Weyl
theorem (STANDARD, cited) the coefficients decompose into Wigner functions $`D^j_{mk}`$, and $`L`$ splits into **cells**
$`(j,q)`$: $`j\in\{0,\tfrac12,1,\dots\}`$ is the left spin and $`q`$ the charge under the right circle, with
$`q\in\{-j-2,\dots,j+2\}`$. Every half-integer $`j`$ occurs because the orbits are $`SU(2)`$ itself (Page, arXiv:0912.4922,
p. 5). Each cell is an ordinary differential system for a vector $`Y(\chi)`$ of at most 9 components, and each
eigenvalue of a cell occurs $`2j+1`$ times. So

```math
N_{TT}(M)=\sum_{(j,q)}(2j+1)\,N_{TT}(j,q),\qquad N_{TT}(j,q)\le N_{TF}(j,q;\,<0),
```

where $`N_{TF}`$ counts eigenvalues on all trace-free tensors of the cell (a TT eigentensor is in particular a
trace-free one). The cells with $`j\le1`$ are 18 in number: 5 for $`j=0`$, 6 for $`j=\tfrac12`$, 7 for $`j=1`$.

**The cell form (Lemma A4; PROVED, matrix entries by computer algebra, re-derived independently).** For a smooth
trace-free tensor in cell $`(j,q)`$,

```math
\langle Lh,h\rangle=c_j\int_0^\pi\big[\,p\,|Y'|^2+w\,Y^*A(x)\,Y\,\big]\,d\chi,\qquad \|h\|^2=c_j\int_0^\pi w\,|Y|^2\,d\chi,
```

with $`p=U\,b^2\sin\chi`$, $`w=K\,b^2\sin\chi`$, $`c_j>0`$ and $`A=\sum_{i=1}^3T_i^*T_i-2\mathring R`$, where the $`T_i`$ are the
angular covariant derivatives in the cell. The entries of $`A`$ are rational in $`x`$ apart from one explicit diagonal
term $`|W_1|^2/a_1^2`$, which is singular at the bolts for the components with $`W_1\ne0`$ there. A referee seat rebuilt
$`A`$ by a different route (linear-system connection, Cartan curvature, a real Cartesian basis, its own spin
representation) and matched it to $`3.6\times10^{-13}`$ in 12 cells at 6 points
([referees/REFEREE-T.md](referees/REFEREE-T.md), item 2).

### 3.2 Analytic lemmas

- **A2 (spectral setting; CITED).** On a closed manifold $`L`$ on trace-free tensors is elliptic and self-adjoint, with
  discrete spectrum, smooth eigentensors and the min-max principle on $`H^1`$ (Schwahn-Semmelmann, arXiv:2507.18463,
  Def. 2.19 and the text after it; the full regularity statement in Besse's book was not opened).
- **A5 (bolts; PROVED).** If $`h`$ is bounded with finite energy, every component $`Y_a`$ with $`W_1\ne0`$ at a bolt
  tends to $`0`$ there. Reason: the energy contains $`\int w|W_1|^2|Y_a|^2/a_1^2`$, so $`\int|Y_a|^2/\chi<\infty`$; with
  $`\int\chi|Y_a'|^2<\infty`$ and Cauchy-Schwarz, $`|Y_a|^2`$ has a limit, which must be zero.
- **H1 (trial tensors; PROVED).** A tensor that is smooth on $`M^\circ`$, bounded, with finite energy, lies in
  $`H^1(M)`$ (logarithmic cut-off at the bolts, which have codimension 2). This justifies the Rayleigh-Ritz trial
  tensors.
- **H2 (trial tensors in the operator domain; motivated by the blind seat's notes (RESULT-BL, Appendices A2-A3,
  [referees/RESULT-BL.md](referees/RESULT-BL.md), which argue smoothness); refereed in release round 2 (correct). H2 is used only
  for the lower side of the tight addendum enclosure; Theorem 1 uses H1 and the first certificate).** The Lehmann-Maehly lower bounds of the second certificate (Section 4.3) need trial tensors in the
  domain of the self-adjoint operator, not only in $`H^1`$. *Statement.* Let $`h`$ be smooth on $`M^\circ`$, bounded,
  with finite energy, and suppose that $`Lh`$, computed classically on $`M^\circ`$, is in $`L^2`$. Then $`h`$ lies in the
  domain of $`L`$ and $`Lh`$ is the classical expression. *Proof.* By H1, $`h\in H^1`$ and its weak derivative is the
  classical one. Let $`\varphi`$ be a smooth tensor on $`M`$ and $`\phi_\epsilon`$ the logarithmic cut-off of H1. Since
  $`\phi_\epsilon\varphi`$ vanishes near the bolts, integration by parts on $`M^\circ`$ gives
  $`Q(h,\phi_\epsilon\varphi)=\langle Lh,\phi_\epsilon\varphi\rangle`$, with $`Q`$ the quadratic form of Section 3.1. As
  $`\epsilon\to0`$, $`\phi_\epsilon\varphi\to\varphi`$ in $`H^1`$ (the estimate of H1, $`\varphi`$ being bounded), so the left
  side tends to $`Q(h,\varphi)`$; the right side tends to $`\langle Lh,\varphi\rangle`$ by dominated convergence, because
  $`Lh\in L^2`$. So $`Q(h,\varphi)=\langle Lh,\varphi\rangle`$ for all smooth $`\varphi`$, hence for all
  $`\varphi\in H^1`$ by density. That is the definition of the domain of the self-adjoint operator of the closed form
  $`Q`$, which on a closed manifold is the closure of $`L`$ on smooth tensors (A2). $`\square`$ *How the hypotheses are met.*
  The trial functions are polynomials in $`\cos\chi`$ times fixed powers of $`\sin(\chi/2)`$ and $`\cos(\chi/2)`$ chosen
  from the bolt exponents, multiplying the elements of the blind seat's bolt-adapted basis, which are bounded tensors;
  the cell form $`Q(u,u)`$ is a finite integral (the seat checks that it agrees with $`\langle Lu,u\rangle`$ to
  $`5\times10^{-10}`$); and the program encloses $`\langle u,u\rangle`$,
  $`\langle Lu,u\rangle`$ and $`\langle Lu,Lu\rangle`$ by quadrature with every integrand certified analytic on a
  neighbourhood of the whole interval, bolts included, so all three are finite. The blind seat's notes argue more,
  namely that these trial tensors are smooth on $`M`$; the lemma needs only the three finiteness facts.
- **A6 (Riccati-Picone identity and jump count; PROVED, refereed).** For any Hermitian matrix function $`S`$ that is
  $`C^1`$ on the pieces of a partition of $`(0,\pi)`$ with cut points $`c`$,

```math
\langle Lh,h\rangle-\mu_0\|h\|^2=\sum_{\text{pieces}}\int\big[\,p\,|Y'+SY/p|^2+Y^*GY\,\big]+\sum_cY(c)^*J_c\,Y(c),
```

```math
G=w\,(A-\mu_0)+S'-S^2/p,\qquad J_c=S(c^+)-S(c^-).
```

  The bolt terms vanish by A5. **If $`G>0`$ on every piece and $`J_c`$ has $`k_c`$ eigenvalues $`\le0`$, the cell has at
  most $`\sum_ck_c`$ eigenvalues $`\le\mu_0`$.** (If there were more, some nonzero $`Y`$ in their span would be orthogonal
  to all non-positive directions of every $`J_c`$; the left side would be $`\le0`$ and the right side $`>0`$.) The
  matrix $`S`$ is found by floating-point work and is *not* part of the proof: any $`S`$ is admissible, and the proof is
  the verification of $`G>0`$ and of the inertia of the jumps in ball arithmetic.
- **G (gauge modes; PROVED from cited facts).** On a closed Einstein 4-manifold with $`\mathrm{Ric}=\Lambda g`$ that is
  not a round sphere: trace-free tensors split orthogonally as TT plus $`\mathrm{Im}\,\delta_0^*`$ (conformal Killing
  operator on one-forms), and $`L`$ preserves both parts (Schwahn-Semmelmann, eq. (2.2) and p. 12). For a gauge
  eigentensor $`\delta_0^*\omega`$ with eigenvalue $`\mu`$: an exact part $`\omega=du`$ has $`\mu=\lambda-2\Lambda`$ with
  $`\Delta u=\lambda u`$, and $`\lambda>\tfrac43\Lambda`$ by the Lichnerowicz bound with Obata's rigidity (Obata 1962,
  Theorem 1 and Theorem A; Page is not a round sphere because its Euler number is 4); a coclosed part has $`\mu>0`$
  (Bochner). Hence **every gauge eigenvalue is $`>-\tfrac23\Lambda`$, and every trace-free eigenvalue below
  $`-\tfrac23\Lambda`$ has its whole eigenspace inside TT.**
- **S (an invariant gauge mode below zero; PROVED, exact arithmetic; the bound is Hall-Murphy's).** The function
  $`u=x`$ is $`U(2)`$-invariant and orthogonal to constants, with Rayleigh quotient

```math
RQ(x)=\frac{2(\nu^4+6\nu^2-15)}{3(\nu^2+1)(3\nu^2-5)}\in[1.883019097,\ 1.883019253]\quad(\text{exact rational bounds}).
```

  So there is an invariant eigenfunction $`u_1`$ with $`\tfrac43<\lambda_1\le RQ(x)<2`$, and $`\mathrm{Hess}_0u_1`$ is a
  nonzero trace-free eigentensor in cell $`(0,0)`$ with eigenvalue $`\lambda_1-2\in(-\tfrac23,0)`$: a gauge mode with a
  negative eigenvalue. The bound $`\tfrac43<\lambda_1\le1.89\Lambda`$ for the Page metric is Theorem 1.1 of Hall and
  Murphy (arXiv:1206.5489); our closed form is an independent check, not a new result.

### 3.3 Assembly

Units $`\Lambda=1`$. The computer-assisted inputs are the rows of the table in Section 4.1 and the tail statement of
Section 4.2.

1. $`N_{TT}(M)=\sum(2j+1)N_{TT}(j,q)`$ and $`N_{TT}(j,q)\le N_{TF}(j,q;<0)`$ (3.1).
2. All cells with $`j\ge\tfrac32`$, and the 14 low cells $`(0,\pm1)`$, $`(0,\pm2)`$, $`(\tfrac12,\pm\tfrac32)`$,
   $`(\tfrac12,\pm\tfrac52)`$, $`(1,\pm1)`$, $`(1,\pm2)`$, $`(1,\pm3)`$: $`L>0`$ on trace-free tensors (tail certificate).
3. Cells $`(\tfrac12,\pm\tfrac12)`$: no trace-free eigenvalue $`\le\tfrac3{10}`$. Cell $`(1,0)`$: none $`\le\tfrac1{10}`$.
4. Cell $`(0,0)`$: the five certified counts
   $`N(\le-\tfrac{33}{20})=0`$, $`N(<-\tfrac{13}8)\ge1`$, $`N(\le-\tfrac7{20})\le1`$, $`N(<-\tfrac{11}{100})\ge2`$,
   $`N(\le0)\le2`$ force exactly two trace-free eigenvalues $`\le0`$: $`\mu_a\in(-\tfrac{33}{20},-\tfrac{13}8)`$ and
   $`\mu_b\in(-\tfrac7{20},-\tfrac{11}{100})`$, both simple.
5. $`\mu_a<-\tfrac23`$, so its eigentensor is TT (Lemma G).
6. $`\mathrm{Hess}_0u_1`$ (Lemma S) is a trace-free eigentensor of cell $`(0,0)`$ with eigenvalue in $`(-\tfrac23,0)`$. The
   only candidates are $`\mu_a`$ and $`\mu_b`$, and $`\mu_a<-\tfrac23`$, so its eigenvalue is $`\mu_b`$. Since $`\mu_b`$
   is simple, its eigenspace is spanned by a gauge tensor, which is orthogonal to TT. So $`N_{TT}(0,0)=1`$.
7. Sum: $`N_{TT}(M)=(2\cdot0+1)\cdot1=1`$. The eigentensor lies in cell $`(0,0)`$, so it is $`U(2)`$-invariant. $`\square`$

## 4. The computer-assisted inputs

All certified inequalities are checked in ball arithmetic (the Arb library through python-flint; Johansson,
arXiv:1611.02831) with $`\nu`$ a ball of radius about $`5\times10^{-26}`$ around the true root, so every statement is
about the true metric and not about a decimal approximation of it.

### 4.1 Certificate 1: Riccati-Picone certificates with exact rational thresholds

For each row, a stored piecewise polynomial $`S`$ (files `code/lowcells/S_*.pkl`) is verified: $`G/w-\mu_0>0`$ by
interval Cholesky on an adaptive cover of both halves of $`(0,\pi)`$, bolts included, and each jump by an interval
Cholesky on a complementary subspace. Near the bolts $`S=S_H+\sin^2\!\chi\,M`$ with an explicit "Hardy part" $`S_H`$ that
cancels every $`1/(1\mp x)`$ term in closed form. Lower counts come from rigorous Rayleigh-Ritz in the same cell form.

| Item | Cell | Certified statement (exact threshold) | Evidence in `certificates/lowcells/` |
|---|---|---|---|
| L1 | $`(\tfrac12,+\tfrac12)`$ | no trace-free eigenvalue $`\le\tfrac3{10}`$ | 284 + 284 leaves; jump at $`\pi/2`$ positive definite |
| L1 | $`(\tfrac12,-\tfrac12)`$ | no trace-free eigenvalue $`\le\tfrac3{10}`$ | 284 + 284 leaves; jump positive definite |
| L2 | $`(1,0)`$ | no trace-free eigenvalue $`\le\tfrac1{10}`$ | 388 + 388 leaves; jump positive definite |
| ctrl-a | $`(0,0)`$ | $`N(\le-\tfrac{33}{20})=0`$ | 1561 + 1561 leaves; jump positive definite |
| ctrl-b | $`(0,0)`$ | $`N(\le-\tfrac7{20})\le1`$ | 3994 + 3994 leaves; jump with one negative direction |
| ctrl-c | $`(0,0)`$ | $`N(\le0)\le2`$ | 4 pieces; two restart jumps with one negative direction each; jump at $`\pi/2`$ positive definite |
| RR-1 | $`(0,0)`$ | $`N(<-\tfrac{13}8)\ge1`$ | one trial tensor, 8000 pieces |
| RR-2 | $`(0,0)`$ | $`N(<-\tfrac{11}{100})\ge2`$ (also at $`-\tfrac1{10}`$) | two trial tensors |

**Controls that must fail, and do** (same code): cell $`(\tfrac12,+\tfrac12)`$ at threshold $`\tfrac12`$ and cell $`(1,0)`$ at
$`\tfrac14`$ (both above the true lowest eigenvalues, about 0.4577 and 0.2009) are NOT certified; Rayleigh-Ritz at <!-- numcheck: ignore -->
$`-\tfrac{163}{100}`$ (below the true $`-1.62990`$) is NOT certified. A referee seat added two more: the ctrl-b
certificate at $`-\tfrac1{10}`$ and the ctrl-a certificate at $`-\tfrac{13}8`$ do not certify
([referees/REFEREE-PROOF.md](referees/REFEREE-PROOF.md), item 3; post hoc). These controls show that the threshold
enters the check; that the certifier is not passing vacuously is shown by a mutation (the stored $`M`$ scaled by 0.7
fails) and by the referee's own independent certificate ([referees/REFEREE-L.md](referees/REFEREE-L.md), items 2-3).

### 4.2 The tail: all cells with $`j\ge\tfrac32`$ and 14 low cells

Dropping the radial energy $`p|Y'|^2\ge0`$ gives, pointwise, $`\mu\ge\inf_x\lambda_{\min}(A(x))`$ for every trace-free
eigenvalue of a cell.

- **$`j\ge4`$, every $`q`$ (closed form).** $`\mu\ge f(j)=\alpha\,j(j+1)-c_0`$ with certified constants
  $`\alpha=2\nu/K\ge0.535788318`$ and $`c_0\le8.698550677`$. Then $`f(4)>0`$ (its value is about 2.017) and $`f`$ is
  increasing.
- **$`j=\tfrac32,\dots,\tfrac72`$ (cell by cell).** Interval Cholesky of a congruence of $`A(x)-\lambda`$ over a cover of
  $`[-1,1]`$; the certified minima over $`q`$ are at least 2.1637, 3.0397, 5.9646, 8.3676 and 12.4351
  (rounded down).
- **The 14 low cells** are certified positive the same way; the smallest certified bound among them is 1.7698 in
  cells $`(0,\pm1)`$.
- In the four remaining cells $`(0,0)`$, $`(\tfrac12,\pm\tfrac12)`$, $`(1,0)`$ this bound is negative; they are the
  subject of 4.1.

Only the *sign* of these bounds is used, so their binary-float thresholds are harmless. All 81 cells with $`j\le4`$
were run (`certificates/tail/`). The sealed "curvature doubled" null of this test turned out to be vacuous, which the
seat disclosed; a referee seat supplied nulls with teeth (a dropped cross term trips the control in 5 cells, a
Casimir without its $`-k^2`$ in 38) ([referees/REFEREE-T.md](referees/REFEREE-T.md), item 5).

### 4.3 Certificate 2: the blind second implementation

A second seat rebuilt the operator from the written specification without opening the first seat's code or report
(it did read the notes and the geometry file of an earlier numerical seat, as its report discloses),
in a different formulation: exact coordinate-basis operators (rational functions of $`t=\tan(\chi/2)`$ and $`\nu`$,
reduced modulo the quartic), a Legendre-Riccati (Jacobi, Morse-index) certificate for an a-priori bound
$`\lambda_{r+1}\ge\rho`$, and Rayleigh-Ritz upper plus Lehmann-Maehly lower bounds on smooth trial tensors. Its brief
did state the target values (disclosed at the top of [referees/RESULT-BL.md](referees/RESULT-BL.md)); counts come from
certificates and enclosures from free computations. Results (`results/blind/BL.json`):

| Cell | Certified |
|---|---|
| $`(0,0)`$ trace-free | exactly 2 negative eigenvalues: $`[-1.6299009178729902,\,-1.6299009178729897]`$ and $`[-0.116996273994213,\,-0.11699627399421297]`$; third eigenvalue $`\ge2`$ |
| $`(0,0)`$ scalar | first nonzero eigenvalue $`1.88300372600578701(3)`$, next $`\ge2.5`$ |
| $`(\tfrac12,\pm\tfrac12)`$ | none $`\le0`$; lowest $`\ge0.4577063946911597`$ |
| $`(1,0)`$ | none $`\le0`$; lowest $`\ge0.20086620987239137`$ |
| control $`S^2\times S^2`$, cell $`j=0`$, same index-certificate code | exactly 1 negative eigenvalue, enclosed at $`-2`$ |

The $`S^2\times S^2`$ control feeds the Lehmann step an exact eigenfunction by hand, so it exercises the index
certificate and the junction code, not the quadrature assembly. The controls of the assembly are two others: the
scalar zero mode (the constants) is enclosed in $`[-2.3\times10^{-25},\,3.4\times10^{-27}]`$, and the second trace-free
eigenvalue equals the scalar eigenvalue minus 2 to all 17 digits, as Lemma S predicts.

**Release fixes of this program.** The release referee read the code of this certificate and found one real
instrument error: the quadrature error bound used the exponent of an $`(n+1)`$-point rule for an $`n`$-point rule and
was too small by a factor $`9`$. That constant, a missing rounding margin in one float comparison, the rounding of the
per-cell floats and a missing check that the verified panels cover all of $`(0,\pi)`$ were corrected in the shipped
programs ([PATCHES.md](PATCHES.md)), and the certificate was re-run from the shipped code: every enclosure in the
table is unchanged (`results/blind/`; the lab run before the fixes is kept in `results/blind/lab-run/`). The two
certificates agree on every low cell. What they share: the transcription of Page's metric from the same source, the
cell decomposition as a cited standard fact, and the ball-arithmetic library. What they do not share: code, the
construction of the operator, and the method of the count.

### 4.4 What a skeptic should check

1. **The cell matrix $`A`$.** It is the largest computer-algebra object. It was re-derived once independently, and the
   blind certificate builds the operator a third way. One informational gap: that $`T_1`$ is exactly diagonal is
   asserted symbolically and checked in floats, not inside the ball arithmetic.
2. **The restart certificates** ctrl-b and ctrl-c are the only ones that use conjugate-point restarts. The first
   referee did not replicate them; the blind certificate confirms both counts by another method.
3. **Lemma G** uses the trace-free version of a decomposition that we opened only in a survey's
   $`\mathcal L_Xg`$ form; the trace-free version is our one-line adaptation. Berger-Ebin (1969) was not opened.
4. **The tight enclosure** rests on the second certificate alone. Its code was read by one referee seat (the release
   referee; one error-constant fix, see Section 4.3).
   The first certificate independently confines the eigenvalue to $`(-\tfrac{33}{20},-\tfrac{13}8)`$, and an earlier
   certified shooting enclosure of ours, $`[-1.629900917897,\,-1.629900917866]`$, contains the tight one; that earlier
   test is scored FAILED on a bar error of ours (Section 8, row PAGE-B3-C).
5. **Data format.** The lab programs read their stored data (the certificates $`S`$, the exact frame data, the
   blind seat's exact cell operators) from Python pickles. Each such file is also shipped as plain-text JSON, and the
   replay tool rebuilds the data from the JSON form and loads no shipped pickle by default (`tools/pkljson.py`;
   [code/README.md](code/README.md)). The JSON route is inspectable, not sandboxed: `cellop.py` calls Python `eval`
   on the formula strings of `sym.json`. The $`S^2\times S^2`$ control of the second certificate needs one shipped
   pickle and is therefore not re-run by default (`--with-s2s2-control`).
6. **The lab proof note** [proofs/PROOF-PAGE.md](proofs/PROOF-PAGE.md) is shipped as it stands in the lab, and
   several of its lines are stale or imprecise. Erratum list (2026-11-28; the note itself is not edited):
   - line 3, "Status: PROOF DRAFT": written before the blind certificate and the release referee round; the status
     of the result is the one given in Section 1 of this paper.
   - line 22, "For j >= 3/2 (infinitely many cells) one closed-form inequality": wrong. Correct: for $`j\ge4`$ one
     closed-form inequality; $`j=3/2,\dots,7/2`$ cell by cell (Section 4.2).
   - line 263, "These nulls fail at the first leaf": they fail on the first leaf examined, after bisection to depth 34
     next to $`\pi/2`$ (a referee's correction that was not applied to the note).
   - line 306 (row A7), "blind certificate v10 pending": stale; it returned and agrees (Section 4.3).
   - lines 349 to 352, "PENDING": stale, same reason.
   - lines 268 to 271: eight certified lower bounds are printed rounded to nearest, some of them upward (3.0398,
     12.4352, 1.770, 13.90, 22.39, 3.485, 14.18, 32.88). Only their sign is used; this paper prints such bounds
     rounded down.
   This paper is the current text.

### 4.5 Finite arithmetic checked in Lean

Some steps of the proof are statements about finitely many rational or real numbers. These are checked by the kernel
of the Lean 4 proof assistant with the Mathlib library (toolchain v4.36.0-rc2), in the file
[lean/PageArith.lean](lean/PageArith.lean) (sha256 beginning `eca07ddb9f31b5bd`; lab check id `a194e46997`: 12 theorems,
no `sorry`, standard axioms only). A control file with one statement made false
([lean/PageArithTeeth.lean](lean/PageArithTeeth.lean): the closed-form tail started at spin $`7/2`$) is rejected, as it
must be (lab check id `578bbc3442`, FAIL).

| Lean theorem | Step of the proof |
|---|---|
| `page_nu_bracket`, `page_quartic_increasing` | the quartic changes sign between $`0.28170155`$ and $`0.28170156`$ and is strictly increasing for $`x\ge0`$: the root $`\nu`$ is unique (Section 2) |
| `page_lemmaS_closed_form_lt_two`, `page_lemmaS_bounds` | the closed form of $`RQ(x)`$ is below 2 for every $`\nu\in(0,1)`$; its printed bounds lie between $`4/3`$ and 2 (Lemma S) |
| `page_gauge_window` | a scalar eigenvalue in $`(4/3,2)`$ gives a gauge eigenvalue in $`(-2/3,0)`$ (Lemmas G and S) |
| `page_thresholds`, `page_tight_window` | the order of the exact thresholds of Section 3.3; the tight enclosure lies inside $`(-33/20,-13/8)`$ |
| `page_tail_closed_form` | with $`\alpha\ge0.535788318`$ and $`c_0\le8.698550677`$, $`\alpha\,j(j+1)-c_0>0`$ for every real $`j\ge4`$ (Section 4.2) |
| `page_low_cells`, `page_cells_upto_four`, `page_cells_below_four`, `page_count` | 18 cells of spin at most 1, 81 of spin at most 4, 68 of spin below 4; the final sum (Section 3.3) |

**What Lean does not check.** That $`\alpha`$ and $`c_0`$ satisfy the stated bounds, every "no eigenvalue below a
threshold" statement and every Rayleigh-Ritz count are interval certificates (Sections 4.1 to 4.3): they are
replayable, not formalised. The exact rational bounds of $`RQ(x)`$ are computed by `rq_x.py`. The cell decomposition
and the analytic lemmas are written proofs. Lean proves each statement as written in the file; that the statements
match the steps of this paper was checked by two seats: the editor and the release referee (round 1).

## 5. Consequences, as the sources state them

**5.1 The Shi-Turiaci conjecture.** Shi and Turiaci (arXiv:2504.00900, Section 4.4.5) wrote that it is reasonable to
conjecture that "the Page geometry has a single negative mode". Theorem 1 proves this: $`N_2=1`$ in their notation.

**5.2 The phase of the saddle.** In the Euclidean path integral of gravity with $`\Lambda>0`$ every closed Einstein
metric is a saddle, and its one-loop factor carries a phase. Shi and Turiaci's main result (their eq. (3.18)) is that
for a generic connected Einstein space other than the sphere

```math
Z_M=(-i)^{N_2-1}\,|Z_M| .
```

With $`N_2=1`$ this gives a real, positive $`Z_{\rm Page}`$, as they anticipated and as Liu found numerically. **That
consequence is theirs.** We prove the count that their formula takes as input; we do not re-derive the formula, the
magnitude $`|Z_{\rm Page}|`$, or any statement about which saddles dominate.

**5.3 Liu's open statement.** Liu (Zenodo 23598158, main text p. 3) computed $`N=1`$ for the Page metric numerically,
including perturbations that depend on the torus angles (sectors $`|n_i|\le3`$), and names what was missing: for
$`b_2^+=1`$ "the open mathematical statement is the upper bound" $`N\le b_2^-`$, which would turn the Biquard-Ozuch
inequality into an equality. For the Page metric $`b_2^-=1`$, and Theorem 1 proves $`N\le1`$. The other case he names,
the Chen-LeBrun-Weber metric ($`b_2^-=2`$), **remains open**.

**5.4 Li-Sun's index.** Li and Sun (arXiv:2610.10425, Section 4, before Lemma 4.5) define $`\iota(g)`$, the number of
negative eigenvalues of $`L_g=\tfrac12(\nabla^*\nabla-2\mathring R)`$ on torus-invariant TT tensors, and use the sign
$`(-1)^{\iota(g)}`$ in their orientation count; they do not evaluate it. Their Question 10.1 asks, among other things,
"Which compact toric Einstein metrics are stable?". For the Page metric the answer "not stable" was already known
(Biquard-Ozuch, Hall-Haslhofer-Siepmann). What Theorem 1 adds is the exact index, a refinement:

- **Corollary.** $`\iota(\text{Page})=1`$, hence $`(-1)^{\iota}=-1`$. *Why this needs one more line.* $`\iota`$ counts only
  torus-invariant modes, so the corollary needs our negative mode to be torus-invariant. It is: the negative eigenvalue is simple and $`L`$ commutes with isometries, so the identity component of the isometry group acts on the real eigenline by a continuous character to $`\{+1,-1\}`$, hence trivially; the mode is invariant under every isometric torus action.
  Since there is no other negative TT
  mode at all, $`\iota=1`$. In their normalisation ($`\mathrm{Ric}=3g`$, $`L_g=L/2`$) the eigenvalue is about
  $`-2.4448514`$, the value in Liu's Table S3. This reading of their definition is ours; it is not checked against any
  statement of theirs, because they print no value of $`\iota`$.
- **Independent support.** A separate sealed test of ours (PAGE-L3 in the scorecard, held) certified index 1 on the
  torus-invariant sector directly, by a different method that works in two dimensions and does not use the $`U(2)`$
  cells: three of the four mirror classes of that sector are certified positive, and the fourth has exactly one
  eigenvalue below a certified bound $`3.28661`$, enclosed in $`[-1.69206,\,-1.62990089]`$, which contains $`\mu_0`$.
  A referee seat re-computed its key step independently (correct with fixes). Its programs are not part of this
  package, its instrument was hashed after the run and not before (disclosed), and the lemma that the four classes
  decouple was requested by the referee as a written step. We cite it as support for the corollary, not as part of
  the proof of Theorem 1.

## 6. The printed master equation of Hennigar-Kunduri-Sievers-Wang

In the $`U(2)`$-invariant cell the TT problem reduces exactly to one second-order equation for the component
$`y=h_{xx}`$, an idea due to Young (1983). Hennigar, Kunduri, Sievers and Wang (HKSW, arXiv:2412.19879, eqs.
(3.4)-(3.10)) print such an equation and report $`\tilde\lambda_0=-6.44142027579817`$, which is $`-1.98928\,\Lambda`$.
Our value is $`-1.62990\,\Lambda`$. We derived the equation ourselves, in their chart
$`g=S[dx^2/A+\alpha^2A\,\sigma_3^2+B(\sigma_1^2+\sigma_2^2)]`$:

```math
y''+C\,y'+D\,y=-\frac{\tilde\lambda}{A}\,y,\qquad C=\frac{2A'}{A}+\frac{B'}{B}-\frac{2F'}{F},\qquad
D=2\Big(\frac{A'}{A}\Big)'-\Big(\frac{B'}{B}\Big)^2-2\Big(\frac{A'}{A}+E\Big)\frac{F'}{F},
```

with $`F=A'/A-B'/B`$ and $`E=(AB)'/(AB)`$. Comparing term by term with the printed equation (exact algebra with $`A`$,
$`B`$ generic):

- **(3.9):** the printed factor $`(3+\nu^2+x^2)`$ must read $`(3+\nu^2x^2)`$. With this edit the printed $`F`$ equals
  $`A'/A-B'/B`$ identically.
- **(3.6):** with the true $`F`$, the printed $`D`$ differs from ours by exactly $`-\tfrac32\,E\,B'/B`$: the printed term
  $`3EB'/(2B)`$ should read $`3EB'/B`$.

| Equation solved | $`\tilde\lambda_0`$ | $`\mu_0/\Lambda`$ | Matches |
|---|---|---|---|
| as printed | $`-6.441420275798`$ | $`-1.989279`$ | HKSW Table 2, to every printed digit |
| printed, only (3.6) edited | $`-6.000970412012`$ | $`-1.853257`$ | nothing published |
| printed, only (3.9) edited | $`-5.747354784568`$ | $`-1.774934`$ | lies in the range $`-5.75<\tilde\lambda_0<-5.74`$ that HKSW quote from Young |
| both edited (= ours, derived) | $`-5.277728869595`$ | $`-1.629901`$ | Theorem 1 and Liu |

**Status and wording.**

- The corrected equation was re-derived by a referee seat in plain coordinates with its own solver; the two tensor
  components the reduction never uses satisfy the eigen-equation to $`1.7\times10^{-13}`$ for the corrected
  eigenfunction and fail for the printed one ([referees/REFEREE-M.md](referees/REFEREE-M.md)). The eigenvalues in the
  table are validated numerics (collocation, several precisions, two independent solvers), not interval-certified.
- "Two edits" means **the two smallest single-symbol edits** that reconcile the printed equation with the correct
  one. It is not a uniqueness statement: the discrepancy in $`D`$ could be repaired in other terms.
- The (3.9) slip turns an apparent singularity of the true equation at $`x=0`$ (exponents 0 and 3) into a genuine
  branch point (exponents 0 and 2.948), and produces the non-integer bolt exponents of HKSW's (3.13). With the edit the
  bolt exponents are integers.
- **Origin: UNDETERMINED.** HKSW's computation used the equation as printed, with both slips (their Table 2 follows
  from it to all digits).
  Young's computation is consistent with the true $`F`$ and the (3.6) slip. Whether the (3.9) slip entered in
  Young's typesetting or in a later transcription, and where the (3.6) slip entered, cannot be decided without
  reading Young's paper (Phys. Rev. D 28, 2436), which we did not open. The sealed test of this diagnosis is scored
  FAILED: it predicted that one term would carry the whole gap, and it takes two.
- **Credit.** Liu (Zenodo 23598158, supplement Section S8) had already found a *different* slip in HKSW, a wrong power
  of $`B(x)`$ in the volume element, which affects their scalar eigenvalues, and had flagged that their tensor value
  disagrees with his, without redoing the tensor calculation. The diagnosis of (3.6) and (3.9) is ours. No erratum or
  second version of HKSW existed at our search date.
- What survives of the earlier work: the reduction to one equation is exact, and the conclusion "one negative mode
  in this sector" (Young; HKSW) is correct. Only the value changes.

## 7. Eigentensors built from symmetries

This part is independent of Theorem 1. Full statements, conventions and hand proofs are in
[proofs/KILLING-EIGENTENSORS.md](proofs/KILLING-EIGENTENSORS.md); the saturation note is
[proofs/PROOF-SAT.md](proofs/PROOF-SAT.md) with [proofs/PROOF-SAT-FIXES.md](proofs/PROOF-SAT-FIXES.md).

### 7.1 The recipe (PROVED by hand, machine-checked, two referee seats each)

Let $`(M^n,g)`$ be connected and oriented with $`\mathrm{Ric}=\Lambda g`$, any signature, $`n\ge4`$. For commuting
Killing fields $`K_1,\dots,K_{n-2}`$ and $`Z`$ in their span, let $`H(Z)`$ be the trace-free part of

```math
S(Z)=\sum_{\sigma\in S_{n-2}}\epsilon_\sigma\Big[\,Z\cdot\omega(K_{\sigma_1},\dots,K_{\sigma_{n-3}};K_{\sigma_{n-2}})+K_{\sigma_{n-2}}\cdot\omega(K_{\sigma_1},\dots,K_{\sigma_{n-3}};Z)\,\Big],
```

where $`\omega(V_1,\dots,V_{n-3};X)=i_{V_{n-3}}\cdots i_{V_1}{*dX}`$ is a twist one-form and $`u\cdot v`$ the symmetric
product.

- **Theorem K2 (all $`n`$).** $`H(Z)`$ is trace-free and divergence-free and $`\Delta_LH(Z)=2n\Lambda\,H(Z)`$. For
  $`\Lambda=0`$ it is locally a Lie derivative of the metric plus a constant multiple of $`g`$. For $`\Lambda\ne0`$ it is
  not of that form on any open set where it is not identically zero, and it vanishes on no open set where the
  $`K_i`$ are independent with non-degenerate span.
- **Theorem K1 ($`n=4`$).** For commuting Killing fields $`A`$, $`B`$:
  $`K(A;B)=\mathrm{tf}\,[A\cdot i_A{*dB}-2A\cdot i_B{*dA}+B\cdot i_A{*dA}]`$ is TT with $`\Delta_LK=8\Lambda K`$.
- **Theorem K3 (Killing triples, $`n=4`$).** For any three Killing fields the same cubic expression misses the
  eigen-equation by one explicit bracket term; for $`\Lambda\ne0`$ there is an explicit TT tensor $`\hat H`$ with
  $`\Delta_L\hat H=8\Lambda\hat H`$ (possibly zero) equal to the cubic tensor up to a Lie derivative of $`g`$; for an
  $`su(2)`$ of Killing fields five combinations are TT eigentensors with no correction.
- **Proposition K4 (Page; computer-assisted; the full count is numerical).** On the Page metric the 24 tensors
  $`\hat H`$ over triples of the $`u(2)`$ isometry algebra span exactly a 16-dimensional space of smooth TT
  eigentensors at $`8\Lambda`$ (exact identities over $`\mathbb Q(\nu)`$). That this is the *whole* $`8\Lambda`$ level is
  a numerical count, not a proof.
- **Corollary K5.** A compact oriented Riemannian Einstein $`n`$-manifold with $`\Lambda>0`$ and an effective isometric
  $`T^{n-2}`$ has $`2n\Lambda`$ in its TT spectrum with multiplicity at least $`n-2`$.

**Limits.** The ingredients (twist forms, constancy of twist scalars, the Leibniz rule for $`\Delta_L`$) are classical
or folklore and are credited in the proof note. On round spheres and on (anti-)de Sitter space the value
$`2n\Lambda`$ is a known level; what is added there is only the formula. One later hand proof (Proposition G1, a gauge
identity used for the second form of $`\hat H`$) has exact machine checks but no referee; the TT and eigen statements
do not depend on it. These tensors solve a massive spin-2 equation with a fixed mass label; we do not call them
graviton modes.

### 7.2 Where the recipe gives everything, and where it cannot (PROOF DRAFT, one referee round, blind-replicated)

Let $`E`$ be the TT eigenspace of $`\Delta_L`$ at $`2n\Lambda`$ and $`KB`$ the span of all $`H(Z)`$ over all commuting
$`(n-2)`$-tuples (plus all $`\hat H`$ when $`n=4`$).

| Space | $`\dim E`$ | $`\dim KB`$ | Saturated? |
|---|---|---|---|
| $`S^4`$ | 105 | 105 | yes |
| $`S^5`$ | 729 | 729 | yes |
| $`\mathbb{CP}^2`$ | 70 | 70 | yes |
| $`S^2\times S^2`$ | 90 | 30 | no |
| $`S^2\times S^3`$ | 315 | 135 | no |
| $`S^3\times S^3`$ | 1102 | 540 | no |

- **Theorem S1.** On $`S^4`$, $`S^5`$, $`\mathbb{CP}^2`$: $`KB=E`$. (The level is an irreducible real module of the
  isometry group and $`KB`$ is a nonzero invariant subspace.) On spheres this tests little, since irreducibility does
  all the work; $`\mathbb{CP}^2`$ is the case with content.
- **Theorem S2.** On the three products, $`KB`$ is exactly one copy of each irreducible "spin 2 on one $`su(2)`$ ideal,
  spin 1 on the others", of dimensions 30, 135, 540. (Every commuting tuple spans a maximal torus; the formula is an
  equivariant multilinear map; a torus-invariant vector in an irreducible module spans a line.)
- **Theorem S2'.** On $`S^2\times S^2`$ the triples add nothing. The count uses that
  $`\mathrm{tf}\{{*F},G\}=2(F^+G^--F^-G^+)`$ is antisymmetric under $`F\leftrightarrow G`$, so that $`\hat H`$ factors
  through $`\mathfrak g\otimes\Lambda^2\mathfrak g`$ (line added at the referee's request).
- **Proposition S3 (what no symmetry formula of this class can reach).** *Class:* tensor fields
  $`T=\mathcal F(K_1,\dots,K_N,g,\epsilon)`$ that are natural under isometries and homogeneous in the volume form
  $`\epsilon`$; factor area or volume forms and factor metrics of a product are **not** in the class. If $`c`$ is an
  isometry commuting with the identity component of the isometry group, then $`c^*T=\pm T`$ with the sign fixed by the
  degree in $`\epsilon`$ and the orientation behaviour of $`c`$. On $`S^3\times S^3`$ four irreducibles of dimension 128
  (512 dimensions in all) are odd under both factor antipodal maps and are out of reach of the class.
- **A wider guess is false.** "Killing fields plus parallel forms span the level" fails on $`S^3\times S^3`$ (at most
  590 of 1102, by the referee's argument).

**How this was tested, including what failed.** The level dimensions were computed without the formula (Casimir on
symmetric spaces, branching), with the Diophantine selection steps checked in Lean 4 (`lean/SatLevel2.lean`; a control
file with one solution dropped fails as it must). The ranks are prime-field ranks of sampled spans, in two runs. A
blind seat reproduced all six pairs by an independent route (embedded coordinates, automatic differentiation,
floating-point singular values). **The sealed test is scored FAILED**: one null item (N1, "non-commuting fields break
the formula") was vacuous on products, where fields of different factors always commute. That was our error in
writing the bar; an amendment with a working null was sealed before the main run and held, and every prediction item
held. The proof draft was written by one seat and judged by one referee seat (no error found; fixes above). The
referee did not re-run the Lean kernel.

### 7.3 An unresolved tension (unsealed; not claimed)

After the sealed test, the first seat found on $`S^2\times S^2`$ two further families built from Killing fields
*and the two factor area forms*, and reported that together with $`H`$ they span all 90 dimensions; the referee
replicated the rank 90. The blind seat, building all pointwise tensors from Killing fields up to degree 3 with the
same area forms, reached only 60 of 90. These two results were not reconciled. Possible explanations include an
enumeration gap in the blind build or an error on either side. Nothing here was sealed. We state it as an open tension and claim neither
number.

## 8. Scorecard

Every test below was written before its run and scored afterwards without moving the bar; all but two, noted below
(PAGE-B8-P1 and PAGE-L3), were also hashed before their runs. The table is
generated from the lab ledger ([SCORECARD.md](SCORECARD.md)). Of the 20 tests behind this package, 9 held and 11
failed. The failures are of two kinds, and all are kept:

- **A prediction was wrong** (information). One term does not carry the master-equation gap; it takes two
  (PAGE-B3c-M). The boundary condition as printed in HKSW's (3.16) gives no negative eigenvalue at all; post hoc, one
  sign flip in it reproduces their table, so (3.16) carries a misprint that their computation did not have
  (PAGE-B3b-Y). The first symmetry formula builds 8 of the 16 exact modes of the Page metric, not all (PAGE-S6).
  Constructions from conformal Killing-Yano forms do not span the other 8, and a loose fit that "worked" also worked
  with a fake ingredient, so it was not claimed (PAGE-S7). At $`\Lambda=0`$ the tensor $`K(A;B)`$ is pure gauge on the
  Kerr metric, against our prediction (PAGE-SK). A Weyl scalar of the negative modes of the Chen-LeBrun-Weber metric,
  predicted to vanish, is small but not zero within the resolution reached (PAGE-B6-D1, PAGE-B6-D1b; these two were
  run on a numerical approximation of that metric and nothing here rests on them).
- **Our bar was wrong** (our error; the measured content is unaffected and is reported in the row). A containment
  condition written the wrong way round (PAGE-B3-C). A control that asserted a one-dimensional eigenspace where an
  earlier test had already shown two dimensions (PAGE-B7-H5). Two nulls that could not fail (PAGE-B8-P3, PAGE-SAT).
  One further disclosure: the bar of PAGE-B8-P1 was sealed late, after its seat had been launched.

Held: the question whether a second downhill direction can be built from the Biquard-Ozuch pair (PAGE-B3-T0; the
candidate is pure gauge), the numerical all-sector count by two seats (PAGE-B4-N), the tail (PAGE-B5-T), the low
cells (PAGE-B5-L), four tests of the symmetry-built modes (PAGE-B6-K8, PAGE-B7-C1, PAGE-B8-P1, PAGE-B8-P2), and the
index of the torus-invariant sector by a second method (PAGE-L3, Section 5.4).

The two certificates of Section 4.1 (exact thresholds) and 4.3 (blind) were run after BAR-L was settled; they are
replications and a re-run with exact thresholds, not new sealed tests.

## 9. Prior work and credit

Search floor: arXiv, INSPIRE and OpenAlex citation trails, Zenodo, and web search, by mechanism and under all names
of the object ("Page metric", "Page instanton", "toric de Sitter saddle", "Hermitian non-Kähler Einstein metric on
$`\mathbb{CP}^2\#\overline{\mathbb{CP}^2}`$", ...), last run on **2026-11-28** (arXiv submissions to 2026-11-24, Zenodo
to 2026-11-28). The public summary is [notes/PRIOR-ART.md](notes/PRIOR-ART.md).

- **At least one negative mode: proved by others.** Hall, Haslhofer and Siepmann (arXiv:1111.4981, Theorem 1.6);
  Biquard and Ozuch (arXiv:2310.10109, Theorem 7 and Example 9); Nifa (Zenodo 22851442, Theorem A, rigorous
  eigenvalue bounds).
- **Exactly one, numerically: found by others.** Young (1983) and HKSW (arXiv:2412.19879) in the $`U(2)`$-invariant
  sector; Liu (Zenodo 23598158; publication date 2026-05-23, record created 2026-10-23) in all torus sectors with
  $`|n_i|\le3`$.
- **New here, as far as our dated search found:** the rigorous upper bound, hence **the first rigorous count for the
  Page instanton**. We do **not** claim the first computer-assisted "exactly one unstable mode" count in gravity:
  Gonçalves (Zenodo 23270506, with certificate data in Zenodo 23222363) reports a computer-assisted proof that
  Choptuik's critical spacetime has exactly one unstable mode under spherically symmetric perturbations, a different
  object and operator (we read the record's description, not the PDF).
- **The October 2026 toric papers.** Li and Sun (arXiv:2610.10425) define the invariant index and ask the stability
  question (Section 5.4). Ozuch (arXiv:2610.08052) proves instability, that is at least one negative mode, for new
  Einstein metrics on connected sums of $`S^2\times S^2`$ (Proposition 6.3) and conjectures it for others; he does not
  count modes of the Page metric. Broder and Lafuente (arXiv:2610.18219, Theorem 3.6) prove that the Page metric is,
  up to scaling and isometry, the only Einstein metric with an effective isometric $`T^2`$ action on
  $`\mathbb{CP}^2\#\overline{\mathbb{CP}^2}`$; that is a uniqueness theorem with no spectral content. Kim and Ozuch
  (arXiv:2611.00139) restate the lower bound. None of these, and none of their citers to 2026-11-24, proves an upper
  bound.
- **Methods.** The Riccati-Picone comparison and Lehmann-Maehly bounds are classical. Computer-assisted work on
  toric Einstein metrics exists (Buttsworth, Hadden, Heyes, Platt and Wiseman, arXiv:2609.32655; abstract read). Lemma
  S's bound is Hall-Murphy (arXiv:1206.5489). The nearest relative of our strategy is Naff and Ozuch
  (arXiv:2509.05470, September 2025), which we missed in the first version. For the blowdown Ricci shrinker, also a
  $`U(2)`$-symmetric space, they split tensors by harmonics, bound the high frequencies and settle the low blocks by
  Barta's technique, a positive comparison function; they find exactly nine nonnegative eigentensors, all accounted for
  by the Ricci tensor and gauge transformations. Their space is noncompact and their operator weighted, so neither
  count implies the other, but the plan of the proof was in print before ours. (Added 2026-12-23.)
- **Downstream use.** Anninos, Baracco, Brian and Denef (JHEP 01 (2026) 141, p. 11) already use that the Page metric
  has one negative tensor mode, citing the numerical work; Theorem 1 puts that input on a proved footing.
- **The master equation.** Section 6: Liu's Section S8 is credited for a different slip and for flagging the
  disagreement.
- **Eigentensors from Killing fields.** Credits for the classical ingredients, and the nearest neighbours (Sumitomo
  and Tandai 1983 on round spheres; Ozuch arXiv:2608.31008; Delay arXiv:2611.09303 and 2611.30754; Boucetta
  arXiv:0704.1363 for the spectrum of spheres), are in the proof note, Section 8. The assembled statements were not
  found in the sources checked (floor 2026-11-28). The saturation map is PARTIAL prior art: the level dimensions are
  in print, and saturation on spheres follows from irreducibility (Rubin and Ordóñez, as cited in arXiv:0906.3845,
  Appendix A; Volkov and Wipf, arXiv:hep-th/0003081).

## 10. What we do not claim

- Human peer review. The referees were seats of our own lab.
- The phase of $`Z_{\rm Page}`$ as our result, its magnitude, or any statement about dominance of saddles.
- Any count for another metric (Chen-LeBrun-Weber, del Pezzo, Ozuch's metrics).
- That the proof is free of cited inputs: Peter-Weyl, elliptic regularity (Besse's appendix) and the Berger-Ebin
  decomposition are standard facts we did not re-open; Page's original 1978 letter was not opened (the metric is
  taken from his 1978 Moscow talk, arXiv:0912.4922).
- Interval-certified eigenvalues for the master-equation variants, or the origin of either slip.
- That the Killing-built tensors are physical graviton modes, or that the $`8\Lambda`$ level of the Page metric is
  proved to be 16-dimensional.
- Either number in the $`S^2\times S^2`$ area-form tension.
- A formal (Lean) proof of Theorem 1 as a whole. Lean checks its finite arithmetic steps (Section 4.5) and the
  integer selection steps of the saturation map. The interval certificates, the cell decomposition and the analytic
  lemmas are not formalised.

## 11. How we would attack the next level

**The next count: Chen-LeBrun-Weber, where numerical work finds two.** The Page proof leans on $`U(2)`$ symmetry: it
turns the problem into ordinary differential systems. The Chen-LeBrun-Weber metric has only a torus of symmetries,
so the cells are two-dimensional, and the metric has no formula.

- *Engine and lemmas to reuse.* Lemma G and the gauge-mode argument carry over verbatim. The index certificate idea
  (a Riccati matrix whose jumps bound the count) and the Lehmann-Maehly enclosures carry over in principle. The metric
  itself is available with a certified error bar in our companion release (certified-chen-lebrun-weber).
- *What we already know does not work.* Our direct two-dimensional attempts did not close; two go/no-go probes are
  rows TT0 and TT1P of the companion release's scorecard.
- *First test.* A control with a known answer exists: the index 1 of the Page metric was re-obtained by a method
  that uses only the torus (PAGE-L3, Section 5.4). The first test on the new metric is the same method on its
  torus-invariant sector (numerical work finds 2 downhill directions for that metric overall).

**The partner mechanism.** On the Page metric the $`u(2)`$ symmetry reaches *both* copies of each irreducible at
$`8\Lambda`$, while on products one maximal torus reaches only one. We do not have a statement that predicts, from the
isometry algebra alone, how many copies are reachable. First test: the Schur triage of the saturation referee
(irreducible level: saturated if and only if nonzero) applied to a non-product Kähler-Einstein 4-manifold.

Open collaboration, inbound only: if you take any of this further, we would be glad to see it built on.

## Open doors

- **The same count for the other toric saddles.** Numerical work finds 2 downhill directions for the Chen-LeBrun-Weber metric and 3 for the Kähler-Einstein metric on the third del Pezzo surface; only lower bounds are proved. *Status:* open according to Liu 2026 (Zenodo 23598158, main text p. 3: the upper bound is the open statement). *Start here:* "How we would attack the next level" (README, and paper.md Section 11); paper.md Section 4 for the certificate method; `code/lowcells/cert_core.py`, `code/blind/lehmann.py`. *Ceiling:* a second rigorous count, and the first for a metric that has no formula.
- **Who introduced which slip.** The printed equation needs two edits, and one of them alone reproduces the 1983 range. *Status:* UNTESTED observation from this work (Young's paper, Phys. Rev. D 28, 2436, was not opened). *Start here:* paper.md Section 6 and `referees/REFEREE-M.md`, item 5: read the printed $`F`$ and $`D`$ of the 1983 paper. *Ceiling:* one page settles a piece of history; no new mathematics.
- **The 60-versus-90 tension on $`S^2\times S^2`$.** Do the symmetries together with the two area forms build every pattern of that level, and with exactly which ingredients? *Status:* UNTESTED observation from this work (unsealed; two seats disagree). *Start here:* `results/saturation/posthoc_kahler2.json`, `code/saturation/posthoc_kahler2.py`, `referees/BLIND-SAT-1.md`. *Ceiling:* an exact description of that level, or a located error in one of the two builds.
- **One recipe with a Kähler form.** Is there a single fixed formula in symmetries and a parallel 2-form that gives patterns at $`2n\Lambda`$ on every Einstein space carrying them? *Status:* UNTESTED observation from this work (proposed by the saturation referee; not attempted). *Start here:* `referees/REFEREE-SAT-1.md`, last two sections; test on a Kähler-Einstein space that is not a product. *Ceiling:* a second general theorem in this family.
- **Is Page's $`8\Lambda`$ level exactly 16-dimensional.** The symmetry-built span is exactly 16 (proved); that nothing else sits at that pitch is a numerical count. *Status:* UNTESTED observation from this work (numerical count in cells up to spin 4). *Start here:* `code/killing/gaps/` and Section 4.15 of `proofs/KILLING-EIGENTENSORS.md`; the certificate method of paper.md Section 4 bounds counts below a threshold and could be adapted to a window. *Ceiling:* a proof that one whole vibration level of a non-symmetric Einstein space is built from its symmetries.

## References

Each entry says what we opened. "Opened" means the full text was read at the place cited.

1. D. N. Page, "Some gravitational instantons", arXiv:0912.4922 (1978 talk, typed 2009). Opened: eqs. (12), (13), (19), (20), (26), pp. 3-5.
2. D. N. Page, "A compact rotating gravitational instanton", Phys. Lett. B 79 (1978) 235. Not opened.
3. R. E. Young, Phys. Rev. D 28 (1983) 2436, doi:10.1103/PhysRevD.28.2436. Not opened (paywalled; used only as quoted by HKSW).
4. R. A. Hennigar, H. K. Kunduri, K. T. B. Sievers, Y. Wang, "Spectrum of the Laplacian on the Page metric", arXiv:2412.19879; J. Phys. A 58 (2025) 405204. Opened: TeX source and published text, eqs. (3.4)-(3.16), Table 2.
5. D. Z. Liu, "Negative modes and one-loop phases of the toric de Sitter saddles", Zenodo 23598158 (2026). Opened: main text and supplement (Section S8, Table S3).
6. X. Shi, G. J. Turiaci, "The phase of the gravitational path integral", arXiv:2504.00900. Opened: eq. (2.16), eq. (3.18), Section 4.4.5.
7. Hall, Haslhofer, Siepmann, "The stability inequality for Ricci-flat cones", arXiv:1111.4981. Opened by an earlier gate: Theorem 1.6.
8. Biquard, Ozuch, "Instability of conformally Kähler, Einstein metrics", arXiv:2310.10109. Opened by an earlier gate: Theorem 7, Example 9.
9. A. Nifa, "Scalar and tensor eigenvalue bounds for conformally Kähler Einstein four-manifolds", Zenodo 22851442 (2026). Opened by an earlier gate: Theorem A.
10. Hall, Murphy, "On the spectrum of the Page and the Chen-LeBrun-Weber metrics", arXiv:1206.5489; Ann. Global Anal. Geom. 46 (2014) 87. Opened: Theorem 1.1.
11. M. Li, S. Sun, "Compact toric Einstein four-manifolds", arXiv:2610.10425 (v2). Opened: Definition 1.7, Section 4 (definition of the index, Lemma 4.5), Theorem 7.4, Question 10.1.
12. Ozuch, "Positive Einstein metrics on infinitely many four-manifolds", arXiv:2610.08052. Opened: Proposition 6.3, Section 8.
13. K. Broder, R. A. Lafuente, "T^2-invariant Einstein metrics on closed 4-manifolds", arXiv:2610.18219. Opened: Theorem 3.6.
14. D. Kim, T. Ozuch, "Blowdowns along Ricci flow in dimension four", arXiv:2611.00139. Opened: introduction (one sentence on instability of the known metrics).
15. E. A. Gonçalves, "Exactly one unstable mode: a computer-assisted spectral count for Choptuik's critical spacetime under spherically symmetric perturbations", Zenodo 23270506 (2026), with certificate data Zenodo 23222363. Record description read; PDF not opened.
16. P. Schwahn, U. Semmelmann, "Einstein metrics, their moduli spaces and stability", arXiv:2507.18463 (v3). Opened: eq. (2.2), Def. 2.18-2.19, pp. 12-13.
17. G. Gibbons, S. A. Hartnoll, "Gravitational instability in higher dimensions", arXiv:hep-th/0206202. Opened: eq. (11).
18. M. Obata, J. Math. Soc. Japan 14 (1962) 333-340, doi:10.2969/jmsj/01430333. Opened: Theorem A, Theorem 1.
19. F. Johansson, "Arb: efficient arbitrary-precision midpoint-radius interval arithmetic", arXiv:1611.02831. Abstract page only.
20. D. Anninos, C. Baracco, S. Brian, F. Denef, "Features of the partition function of a Λ>0 universe", JHEP 01 (2026) 141, arXiv:2505.11330. Opened: pp. 8, 11.
21. Buttsworth, Hadden, Heyes, Platt, Wiseman, "The Kähler-Einstein metric on the third Del Pezzo surface", arXiv:2609.32655. Abstract only.
22. Standard facts not opened: Peter-Weyl for $`SU(2)`$ (Bröcker and tom Dieck, GTM 98, Ch. III); elliptic regularity and spectral theory (Besse, *Einstein Manifolds*, 1987, Appendix); M. Berger and D. Ebin, J. Differential Geom. 3 (1969) 379-392.
23. For Section 7: the sources opened and not opened are listed in [proofs/KILLING-EIGENTENSORS.md](proofs/KILLING-EIGENTENSORS.md), Section 8, and in [referees/REFEREE-SAT-1.md](referees/REFEREE-SAT-1.md) (Semmelmann and Weingart, arXiv:2012.07328, Section 2; Volkov and Wipf, arXiv:hep-th/0003081, eqs. (4.14), (4.22)).
24. K. Naff, T. Ozuch, "Linear stability of the blowdown Ricci shrinker in 4D", arXiv:2509.05470. Opened: abstract, Sections 1.3-1.4, the remark on Barta's trick. Added 2026-12-23.

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*

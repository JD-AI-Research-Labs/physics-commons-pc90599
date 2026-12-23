# A separable interval through inverse temperature one half

## 1. Statement and method

Let $S=\sigma/2$ with the usual three Pauli matrices. Use unit coupling, no field, and set

$$
 H_n=\sum_{i=1}^{n-1} S_i\cdot S_{i+1}, \qquad
 H_L^\circ=H_L+S_L\cdot S_1 .
$$

**Theorem.** For every even $L\ge4$ and $0\le\beta\le1/2$, the Gibbs operator $\exp(-\beta H_L^\circ)$ is fully separable.

Write $P\succeq Q$ if $P-Q$ belongs to the closed convex cone of nonnegative sums of tensor products of positive single-qubit matrices. This order is preserved by tensoring with a separable operator on disjoint sites. The theorem implies the statement for normalized states.

The starting point is [Y. Sultan Abylkairov's submission #5212](https://github.com/OpenRSI-Foundation/physics-commons/issues/5212) and its [proof for 0.41](https://github.com/sultan11th/physics-commons-research/blob/13506c4ffea9c5a35a2a8aa41856a1f8c6ef7d5d/pc-90599/proof.md). We use its seven bond labels, boundary induction, Pauli shifts and single-site closure framework. Here we cut the exact time-ordered transfer with a rank-one projection on the entire scalar history space. The resulting path has an extra traced spin at each end. This absorbs most of the short-range errors. Reflected paths bound the tails. A weighted comparison valid for the removal of any number of sites controls how much these errors cost in the separable order. The new comparison and the asymmetric closure are certified below.

All inequalities involving finite numerical checks use the accompanying integer and rational calculation. The displayed decimal parameters specify exact rationals. Rounded diagnostics in the output have no role in the checks.

## 2. A path with two traced spins

Let $\tau$ denote normalized trace, possibly on a specified subset. Define

$$
 A=\tau e^{-\beta H_2},\qquad Z=\tau e^{-\beta H_3},\qquad
 z=A/Z,\qquad
 X_n=\frac{z^n}{A}\tau_{1,n+2} e^{-\beta H_{n+2}},
 \qquad X_L^\circ=z^L e^{-\beta H_L^\circ}.
$$

Thus $X_0=1$, and $X_1=I$ by rotation invariance. Also $z\le1$. In an eigenbasis of $H_2$ tensored with a spin basis, the diagonal elements of $e^{-\beta H_3}$ dominate the exponentials of the diagonal entries of $-\beta H_3$ by Jensen's inequality. Averaging over the last spin and applying Jensen again removes the last bond.

A Pauli word on $n$ sites is indexed by letters $w_i\in\{0,1,2,3\}$, coding $I,X,Y,Z_{\rm Pauli}$. Products of letters use bitwise XOR $\oplus$ up to phase. The coefficients we need vanish unless $\bigoplus_i w_i=0$ by invariance under the three half turns. On a path write $w_i=p_{i-1}\oplus p_i$, where $p_0=p_n=0$. Thus $n-1$ virtual colors uniquely encode the word. On a cycle four choices of the common XOR offset give the same physical word.

### 2.1 Transfer kernels

Use bond histories $h$ consisting of $k\ge0$ events with colors $a_j\in\{1,2,3\}$ and times $0<t_1<\cdots<t_k<1$. Give each color sequence measure $(\beta/4)^k\,dt_1\cdots dt_k$ and restrict this measure to histories of cumulative color $p=\bigoplus a_j$, obtaining $\mu_p$. The total masses are

$$
 \mu_0(1)=A=(3e^{-\beta/4}+e^{3\beta/4})/4,\qquad
 \mu_p(1)=B=(e^{3\beta/4}-e^{-\beta/4})/4\quad (p\ne0).
$$

Indeed the numbers of sequences are $(3^k+3(-1)^k)/4$ and $(3^k-(-1)^k)/4$ respectively. Write the ordered product on one bond endpoint as $\phi(h)\sigma^p$ with $\sigma^0=I$. Taking determinants gives $(-1)^k\phi(h)^2=(-1)^{[p\ne0]}=:s_p$.

At a site between histories $h,k$ of colors $p,q$, multiply all the Pauli matrices in their combined time order and divide by $\phi(h)\phi(k)$. This equals $K_{pq}(h,k)\sigma^{p\oplus q}$. Here $K_{pq}$ is the phase of $\sigma^p\sigma^q$ times the sign from interchanging distinct colors as the two lists merge. In particular

* $|K|=1$ almost everywhere, and transposing both histories exchanges $K_{pq}$ with $K_{qp}$ without conjugating.
* Let $\delta(p,q)$ be 1 for distinct nonzero $p,q$ and 0 otherwise. The kernel is $i^{\delta(p,q)}$ times a real function. Reversing both histories by reflecting time and reordering multiplies it by $(-1)^{\delta(p,q)}$. This follows by taking adjoints of the ordered products.

Use $K_{pq}$ also for the integral operator from $L^2(\mu_q)$ to $L^2(\mu_p)$. Every site contributes $zK_{pq}$ and its physical letter. Each inner bond contributes $s_p$ and integration with $\mu_p$. These rules follow by expanding the exponential, assigning one event to each selected term and summing time orderings. The determinant identity accounts for all bond phases and minus signs. Absolute convergence follows by summing the unsigned event weights. For the cycle, contract cyclically and sum the compatible colors. For $X_n$, tracing the two extra spins forces cumulative color zero on both outside bonds. The kernel between an empty history and a color-zero one is 1, so the two boundary vectors are $u=1/\sqrt A$ in $L^2(\mu_0)$.

### 2.2 Cuts and runs

Insert on each bond the two alternatives $P$ and $Q$, with $P_0=|u\rangle\langle u|$, $P_p=0$ for $p\ne0$ and $Q_p=1-P_p$. The first alternative cuts the tensor into paths. A run of $m$ consecutive $Q$ bonds between cuts has operator $D_m$ on $m+1$ sites, with both boundary vectors $u$. This includes $D_0=I$. Sorting by the first cut gives

$$
 D_m=X_{m+1}-\sum_{j=0}^{m-1} D_j\otimes X_{m-j}.
 \tag{1}
$$

The cut between the two factors has virtual color zero. On the cycle, the term with no cuts is denoted $D^\circ$. All other terms are products of the $D_m$ on the arcs between cuts. One cut gives a single path around the ring.

In particular $D_1$ has a common coefficient $-c$ on each $\sigma^p\otimes\sigma^p$ for $p\ne0$, with

$$
 c=z^2\|K_{p0}u\|_2^2\ge0.
$$

There can also be a scalar term. The checker gives $c\le C=109/800$.

## 3. Seven labels and boundary fields

Use the base of #5212 with

$$
 \eta=1-\beta/3+\beta^2/9,\qquad 31/36\le\eta\le1.
$$

The seven labels $0,i,i'$ ($1\le i\le3$) have weights $1,-c,c/3$. A site is encoded by the polynomial

$$
 W(\alpha,\gamma\mid b,h)=(1+\eta\alpha\cdot b)I+
 (\alpha+b+\alpha\times h+b\times\gamma)\cdot\sigma .
$$

The constant, components of $\alpha$, and components of $\gamma$ encode the left labels $0,i,i'$ and similarly $1,b,h$ encode the right labels. The coefficients of the polynomial are the site entries. Write $B_m$ for the path with external labels zero and all $m$ internal labels nonzero, including each internal weight once. Write $B^\circ$ for the cycle with every label nonzero. Put

$$
 \Delta_m=D_m-B_m,\quad m\ge1,\qquad \Delta^\circ=D^\circ-B^\circ .
$$

Both run operators are rotation invariant, and the same holds for the differences. For any affine $Y(b,h)=Y^0+\sum b_iY^i+\sum h_iY^{i'}$ let

$$
 \begin{aligned}
 (\mathcal T Y)(b,h)={}&Y^0\otimes(I+b\cdot\sigma)\\
 &-c\sum_iY^i\otimes(\sigma^i+\eta b_i I+(e_i\times h)\cdot\sigma)\\
 &+(c/3)\sum_iY^{i'}\otimes(b\times e_i)\cdot\sigma .
 \end{aligned}
$$

For a left field $\xi=(\alpha,\gamma)$ put $E_0=1$, $E_1(\xi\mid b,h)=W(\xi\mid b,h)$ and for $n\ge2$ set

$$
 E_n(\xi\mid b,h)=
 (\mathcal T E_{n-1}(\xi\mid\,\cdot\,))(b,h)
 +\sum_{m=1}^{n-1} E_{n-m-1}(\xi\mid0)\otimes\Delta_m .
 \tag{2}
$$

These operators are separately affine in the two fields. At zero fields $E_n(0\mid0)=X_n$. Indeed expand each run in the cut expansion as $B_m+\Delta_m$. If the last site belongs to a difference run then that whole run occurs in the sum in (2), and the preceding bond is a cut if present. Otherwise the new site has the base tensor. The field-dependent components on the previous site pass only a base label across the new bond. A difference run meeting a boundary is independent of the field at that boundary.

Let $C_L$ be the contraction of the two ends of $E_{L-1}$ with a single base tensor at site $L$, including both incident bond weights. Then

$$
 X_L^\circ=C_L+
 \sum_{m=1}^{L-1}\ \sum_{R\ni L} X_{L-m-1}\otimes\Delta_m(R)
 +\Delta^\circ .
 \tag{3}
$$

Here $R$ runs over the $m+1$ cyclic paths of $m+1$ sites containing $L$, with start distinguished even when the path spans all sites. Indeed the middle sum accounts for the difference run containing site $L$ when there is at least one cut. The remaining sites form an arbitrary path. $C_L$ includes the no-cut base cycle.

## 4. Bounding the differences

Use the sum of absolute Pauli coefficients $\|\cdot\|_1$. For $m\le9$ the checker bounds the two parts of $\|\Delta_m\|_1$ with last letter identity and with last letter nonidentity. Their sum is denoted $r_m$. It computes $\|\Delta^\circ\|_1$ bounds directly for $L=4,6,8$. Section 7 explains this finite computation. Here we treat the tails.

### 4.1 Parity and kernel bounds

Decompose each $L^2(\mu_p)$ into even and odd functions under time reversal, in that order. Both $Q$ and $P$ respect this splitting. In the block from color $q$ to $p$, the two parities must differ by $\delta(p,q)$ modulo 2. Define a symmetric nonnegative matrix $T$ on these eight sectors. Entries with forbidden parity are zero. The remaining entries bound the Hilbert–Schmidt norms of the corresponding blocks of $z Q_p K_{pq} Q_q$.

| Colors | Bound |
|---|---:|
| $p=q=0$ | .052 |
| exactly one zero | .061 |
| equal nonzero, even | .144 |
| equal nonzero, odd | .071 |
| distinct nonzero | .102 |

For $p=q=0$ subtract the constant kernel 1 before projecting. The difference is supported on two nonempty histories, giving the bound $2(A-1)$ since $z\le1$. With exactly one zero the squared norm before parity restriction is $z^2AB-c$, by subtracting the projection onto $u$. For equal nonzero colors the full norm is at most $B$. Two single-event histories of that color have kernel 1. Removing that rectangle leaves the odd block unchanged and bounds its squared norm by $B^2-(\beta/4)^2$. For distinct nonzero colors the two parity blocks have equal Hilbert–Schmidt norms. To see this, interchange the two colors throughout the histories, which preserves time parity and the interleaving sign and reverses the fixed Pauli phase. Transposition swaps the two histories. Together these identify the two blocks up to sign and isometries. Each norm is therefore at most $B/\sqrt2$. The scalar bounds are verified in `bounds.py`.

### 4.2 Reflected endpoints

For each choice of the first five marked colors $p_1,\ldots,p_5$ after a cut, let $f$ be the endpoint vector obtained by contracting the five sites from $u$ up to and including projection $Q_{p_5}$ on the outgoing bond. It lies in sector $(p_5,\sum_{i=1}^{4}\delta(p_i,p_{i+1})\bmod 2)$. Its norm satisfies the exact identity

$$
 \|f\|_2^2=\left|D_9[p_1,p_2,p_3,p_4,p_5,p_4,p_3,p_2,p_1]\right|.
$$

The bracket indexes a virtual color word. Indeed adjoining the transposed half gives that coefficient up to bond signs, because $Q^2=Q$. Each factor has a constant phase times a real kernel and the projectors are real, so taking the modulus converts the bilinear pairing to the squared norm. There is only one virtual word for a given physical path word.

Let $F$ sum upper bounds on these norms separately in each sector. For $m\ge10$, contracting two such ends with $m-9$ intermediate sites and using operator norm at most Hilbert–Schmidt norm gives

$$
 \|D_m\|_1\le F^{\mathsf T}T^{m-9}F,\qquad
 \|D^\circ\|_1\le\operatorname{tr}T^L .
$$

For the cycle use the absolute trace bound by the product of Hilbert–Schmidt norms, valid for two or more factors. Summing the sector paths counts all virtual choices even if several yield the same physical word.

Let $N$ be the six-by-six matrix indexed by the nonzero base labels. Its unprimed diagonal is $C$, the transitions $i\to j'$ and $i'\to j$ for $i\ne j$ have entries $C/3$ and $C$ respectively, and the rest are zero. With $e=(1,1,1,0,0,0)^{\mathsf T}$,

$$
 \|B_m\|_1\le C e^{\mathsf T}N^{m-1}e,\qquad
 \|B^\circ\|_1\le\operatorname{tr}N^L .
$$

These are absolute label weights with $\eta\le1$. Add the two path bounds to define $r_m$ for $m\ge10$. Add the two trace bounds for $\Delta^\circ$ when $L\ge10$.

## 5. Removing several sites in the separable order

A list of triples $(s,h,f)$ allows the fields $(s \hat n,\chi h \hat n)$ for any unit vector $\hat n$ and sign $\chi=\pm1$. The last coordinate $f$ is a comparison factor for that field. Use two families of lists, specified in `data.py`.

* For $\xi=0$ use `FREE` at every length $n\ge1$ and $\kappa=.60$.
* For $\xi=(Q_*\hat n,\chi U\hat n)$ with $Q_*=.65$, $U=.29$, use `A1`, `A2`, `A3` at lengths $1,2,3$ and `A4` thereafter, with $\kappa=.56$.

The target for each listed field $a$ is the simultaneous set of inequalities

$$
 E_n(\xi\mid a)\succeq
 \kappa^d f(a)\ E_{n-d}(\xi\mid0)\otimes I^{\otimes d}
 \qquad(1\le d\le n).
 \tag{4}
$$

In particular every such operator is separable. The factor $f$ occurs only once, regardless of how many sites are removed.

For $n=1$, the free claim needs $1-s\ge\kappa f$. In the second family let $x$ be the cosine between the two field directions. The cross terms in $W$ are perpendicular to their span. The required positivity follows from

$$
 1-\kappa f+\eta Q_* s x\ge
 \sqrt{Q_*^2+s^2+2Q_*sx+(Q_*h+Us)^2(1-x^2)}.
$$

`check_start` checks both extreme $\eta$ values by testing the left side's sign and minimizing the quadratic after squaring on $[-1,1]$.

### 5.1 Paying for a difference run

Fix $n\ge2$ and assume (4) for all smaller lengths. Rotate the target field to $(s e_z,\chi_0 h e_z)$. Write $Y(a)=E_{n-1}(\xi\mid a)$ and let $f_{\rm prev}(0)$ be the zero-field factor of its list. In (2), a term with $m$ marked bonds can be charged against $Y(0)$ with divisor $\kappa^m f_{\rm prev}(0)$ by (4).

More precisely, for a Pauli word $P$ on the first $m$ sites of a run and any last letter $D$, both $I\pm P\otimes D$ are separable by diagonalizing the individual letters. If $D$ is $X$ or $Y$, one can instead use

$$
 I\otimes(\omega I+\nu s\,\sigma^z)\ \pm P\otimes D
 \succeq 0,\qquad \nu=3/2,\qquad
 \omega\ge\sqrt{1+\nu^2 s^2}.
$$

Average the products $(I+tP)\otimes(\omega I+\nu s\,\sigma^z\pm tD)$ over $t=\pm1$. The first factor is separable and the second is positive. Multiplying the resulting shift by (4) is legitimate because the shift on the final site is positive and the shorter prefix is separable.

Use two caps $J,V$ per transition as in `steps` in `data.py`. For $m\le n-1$ sum the identity-ending bounds divided by $\kappa^m f_{\rm prev}(0)$ into $J$ and the nonidentity-ending bounds with the same divisor into $V$. Put the entire infinite tail into $J$ whenever it is included. When the specified $V$ is zero, charge everything to $J$. The bounds in `check_shifts` round upwards or include extra terms, so these fixed caps cover every length. The three nonidentity endings carry equal total norm by simultaneous cyclic permutation of the spin axes. The rotation to $e_z$ causes no loss because each difference operator is invariant.

Consequently, after absorbing all the difference runs, (2) dominates the base attachment $\mathcal T Y$ with its $Y^0$ coefficient replaced by $v_* I+w_*\sigma^z$, where

$$
 v_*=1-J-V(1+2\omega)/3,\qquad w_*=(1-V)s.
 \tag{5}
$$

Here $\omega$ is a rational upper bound as specified in `data.py`. Spare cap simply adds positive single-site shifts.

### 5.2 Two-qubit moment certificates

A previous list creates rows $(q,u,f)$ with $u=\pm h_{\rm prev}$, $q=s_{\rm prev}$, taking one row when $h_{\rm prev}=0$. A row uses the following unnormalized two-qubit matrix with real parameters $(v,w,a,b,y,t)$.

$$
 v I\otimes I+w I\otimes Z+a Z\otimes I+b Z\otimes Z
 +\tfrac12 y(X\otimes X+Y\otimes Y)
 +\tfrac12 t(Y\otimes X-X\otimes Y).
 \tag{6}
$$

Here $X,Y,Z$ inside the displayed tensor denote Pauli matrices. The checker verifies

$$
 v\pm b\ \ge\ \sqrt{(w\pm a)^2+y^2+t^2}
 \quad\text{for both signs}.
 \tag{7}
$$

These inequalities imply positivity of (6) and of its partial transpose by examining the two parity blocks. By the [two-qubit PPT criterion of M., P. and R. Horodecki](https://arxiv.org/abs/quant-ph/9605038), the matrix is a sum of products $(I+n\cdot\sigma)\otimes V_n$ with $|n|=1$ and $V_n\ge0$. This also covers zero mass.

Replace the first factor of each product by $Y(q n,u n)$. The resulting sum over all rows gives precisely the shifted attachment in (5) for $\chi_0=1$, provided that the following moment equations hold.

$$
 \begin{aligned}
 \sum(v,w)&=(v_*,w_*),\\
 \sum q(a,b,y,t)&=(-c\eta s,-c,-2c,-2ch),\\
 \sum u(a,b,y,t)&=(0,0,0,-2cs/3).
 \end{aligned}
 \tag{8}
$$

Indeed $Y$ is affine, so the first-qubit Pauli coefficients of (6) are exactly the moments of $n$ weighted by $V_n$. The transverse antisymmetric tensor in (6) has entries $(e_i\times e_z)_j$. This gives the two cross products in $\mathcal T$ with their stated signs. For $\chi_0=-1$ reverse both $u$ and $t$ in every row.

For $d=1$ use weights $D_j=1$ on the zero-field row and 0 elsewhere. For $d\ge2$ use $D_j=f_j$ from the previous list. For either choice require

$$
 \sum_j D_j (v_j\pm w_j)\ \ge\ \kappa f_{\rm target}
 \quad\text{for both signs}.
 \tag{9}
$$

To see sufficiency for $d=1$, keep just the zero-field row and use separability for the rest. For $d\ge2$, apply (4) to each previous field with removal length $d-1$. The common remaining operator on the prefix is $E_{n-d}(\xi\mid0)\otimes I^{\otimes(d-1)}$. The sum of the weighted last-site matrices is at least $\kappa f_{\rm target} I$ by (9). This proves (4) at length $n$ for every $d$.

The 136 tables in `tables.json` cover all transitions, target rows, the two choices of $D_j$ and both endpoints of $\eta$, at $c=C$. The checker converts the stored integers divided by $10^9$ to exact rationals. It sets $v,w$ in the zero-field row by the first equation of (8), and solves the remaining equations using the last pair of rows with common $q>0$ and opposite nonzero $u$. It then checks (7)–(9) on these exact values. At $c=0$ use only the zero-field row with $v=v_*,w=w_*$ and other parameters zero. The checker verifies (9) in that case as well. Convex interpolation first in $\eta$, then in $c$, gives all parameters needed. This finishes the induction.

## 6. Closing the ring

In $C_L$ the two fields of $E_{L-1}$ may be chosen as

$$
 (Q_*a',\chi' U a')\quad\text{on the left},\qquad
 (s a,\chi g a)\quad\text{on the right},\qquad
 s=.78,\quad g=.44.
$$

These choices are available at all $L-1\ge3$. We show that

$$
 C_L\succeq (1-M_*) X_{L-1}\otimes I,\qquad M_*=.799 .
 \tag{10}
$$

Represent the last-site attachment by positive matrices $v(I+w\cdot\sigma)$, $|w|\le1$, paired with those two fields. Average each atom over simultaneous proper rotations of $a,a',w$. For such averages the rank-two tensor is determined by the dot product divided by 3. The rank-three tensor is the alternating tensor times the scalar triple product divided by 6. This follows by rotation invariance and contracting with the identity or alternating tensor. Write $T_a=(a\times a')\cdot w$.

By expanding the base attachment and the two fields, the required nonconstant invariants are

$$
 \begin{aligned}
 \sum v a\cdot w&=-3c/s,&
 \sum v a'\cdot w&=-3c/Q_*,\\
 \sum v a\cdot a'&=p,\qquad p=3c^2\eta/(sQ_*),\\
 \sum v\chi T_a&=2c^2/(gQ_*),&
 \sum v\chi' T_a&=-2c^2/(sU).
 \end{aligned}
$$

In particular the unprimed–primed site entry has bond weight product $-c^2/3$. The single-field dot products must vanish with their respective sign multipliers. The mutual dot product must vanish with $\chi$, $\chi'$ and $\chi\chi'$, and the triple product with multipliers $1,\chi\chi'$.

Put $\tau=c/C$. Use the following two classes. Each splits its mass $v$ equally between the two values of $\chi$.

| Relation | $v$ | $\ell$ | $r$ | $T$ |
|---|---:|---:|---:|---:|
| $\chi'=-\chi$ | .666 | .424 | .517 | $C^2(1/(gQ_*)+1/(sU))$ |
| $\chi'=\chi$ | .133 | $3C/s-.424$ | $3C/Q_*-.517$ | $C^2(1/(gQ_*)-1/(sU))$ |

Choose $a\cdot a'=p/(2v)$ and prescribe

$$
 v a\cdot w=-\tau\ell,\qquad v a'\cdot w=-\tau r,\qquad
 v T_a=\chi\tau^2 T.
$$

The stated moments follow by addition. Such $w$ exists with norm at most 1 exactly when, writing $p_*=3C^2\eta/(sQ_*)$ and assuming $p_*<2v$,

$$
 v^2-(\ell^2+r^2)\tau^2+
 (p_*\ell r/v-p_*^2/4-T^2)\tau^4\ge0 .
$$

Indeed resolve $w$ into the plane of $a,a'$ using their Gram matrix and its perpendicular direction. At each endpoint of $\eta$ the polynomial decreases in $\tau^2\in[0,1]$ and is positive at 1, as checked by `check_close`. Concavity in $\eta$ suffices between the endpoints. Thus the attachment uses mass $M_*$ and matches all nonconstant moments. The unused constant part is $(1-M_*)E_{L-1}(0\mid0)\otimes I$, proving (10).

For the difference runs in (3) let $f=.778$ be the zero-field factor of `FREE` and $\kappa=.60$. If the other $m$ sites of $R$ all come from one end of the path $1,\ldots,L-1$, the shift needed is at most $r_m/(f\kappa^m)$ by (4). For sites at both ends, use (4) twice with divisor $f^2\kappa^m$. Reflection symmetry of $X_n$ permits either end to be removed. There are two one-ended intervals and $m-1$ two-ended intervals. The no-cut residual uses $d=L-1$. Hence a sufficient inequality is

$$
 M_*+\sum_{m=1}^{L-1}\frac{(m-1+2f)r_m}{f^2\kappa^m}
 +\frac{\|\Delta^\circ\|_1}{f\kappa^{L-1}}\le 1 .
 \tag{11}
$$

The checker verifies this directly for $L=4,6,8$. For even $L\ge10$ it includes the entire path series and uses the trace estimate at 10. Indeed $T$ is symmetric and $N$ is diagonally similar to a symmetric matrix. Both have maximum row sum below $\kappa$. Thus their traces of even powers divided by $\kappa^L$ decrease. The smallest certified slack in (11) exceeds .008. Equations (3), (10) and (11) prove the theorem.

## 7. Reproducing the finite bounds

### 7.1 Integer powers

`moments.cpp` computes Pauli coefficients of $(-4H)^k$ for $0\le k\le36$. On an open chain with $m$ free virtual colors, changing color $p_j$ by XOR with $a\ne0$ multiplies the two incident physical letters by $\sigma^a$ up to phase. Only the real part is required because the powers are Hermitian. Write $d=p_{j-1}\oplus p_{j+1}$ and $w=p_{j-1}\oplus p_j$.

* For $d=0$ the two letters agree. The multiplier including the minus sign is $+1$ if $w$ is neither 0 nor $a$, and $-1$ otherwise.
* For $d\ne0$ the multiplier vanishes in the real part unless $a=d$. In that case the two letters are either $0,a$ or the other two nonzero letters in some order. The multiplier is $-1$.

These rules hold in either direction of the update. For a cycle fix the wrap color to zero. A change to that bond is followed by offsetting all colors by $a$, so every free color is XORed by $a$. The rules are invariant under permuting the three colors, allowing storage of one representative per orbit. Path outputs keep only the two outside bond colors zero for the traced sites. For $A$ the code keeps the scalar coefficient on the two-site chain. The largest possible absolute value of any computed power coefficient is at most $33^{36}<2^{191}$ by the absolute row sums. The three unsigned 64-bit limbs compute modulo $2^{192}$, and the checker takes the unique signed representative.

### 7.2 Certified polynomial arithmetic

Put $t=2\beta\in[0,1]$, $K=36$, $S=2^{120}$. `series.py` represents a scalar as $P(t)/S$ with uniform absolute error at most $e/S$, where $P$ is an integer polynomial of degree at most $K$. Initial coefficients divide the integer moments by $8^k k!$. The omitted Taylor tail for $b$ Hamiltonian bonds is bounded by

$$
 \frac{(3b/8)^{K+1}}{(K+1)!}
 \left(1-\frac{3b}{8(K+2)}\right)^{-1}.
$$

The same bound for one bond is below $1/S$ for the scalar $B$. Each coefficient rounded down costs at most one unit in $e$. For a product of two such balls $(P,e),(R,d)$ the code forms $PR$ exactly. It adds the absolute coefficient sum above degree $K$ to $\|P\|_1 d+e(\|R\|_1+d)$, divides upwards by $S$, and charges rounding on the retained coefficients. Here polynomial norms are sums of absolute coefficients. Reciprocal approximation for $Z$ is certified from the computed residual $1-ZY$ divided by a positive lower bound on $Z$.

For a polynomial with coefficients $a_j$, its degree-$K$ Bernstein coefficients on $[0,1]$ are $\sum_{j\le i} a_j\binom{i}{j}/\binom K j$. They bound the polynomial by their minimum and maximum because the Bernstein basis is nonnegative and sums to 1. The checker accounts for integer floors and the uniform error. A triangle bound suffices when all coefficients have one sign.

The normalized padded path multiplier for $X_{m+1}$ is $z^m/Z$. Equation (1) is applied in the virtual basis by splitting at zero colors. For $B_m$, each consecutive unequal pair of nonzero colors toggles the primed status, and equal colors require unprimed labels. End labels must be unprimed. The explicit product uses one factor $c$ per bond, $1/3$ per primed label and $\eta$ per equal pair, with the signs of the cross products and weights. The code treats the low-order color as the first color for splitting. The first- and last-identity norms agree by path reflection, so the low-order color also suffices to classify the endpoint for the shifts. When assembling an arc by shifting a color into the low-order position, `cycles` reads the arc in reverse. Each $D_m$ coefficient is unchanged under reversal by transposition of the kernels, since $K_{pq}^{\mathsf T}=K_{qp}$ and $Q_p^{\mathsf T}=Q_p$. For a cycle `bounds.py` sums over the four XOR offsets. For each offset it subtracts every nonempty subset of eligible cuts using the products of (1) on the arcs, and subtracts the no-cut base with both possible initial prime statuses. This gives $\Delta^\circ$.

Finally `verify.py` sums both tail majorants after division by $\kappa^m$, including their first moments. For a term $x l^{\mathsf T} M^{m-j}r/\kappa^m$, the remaining sum from 28 onward uses the starting bound $x\|l\|_1\|M^{28-j}r\|_\infty/\kappa^{28}$ and ratio $\|M\|_\infty/\kappa<1$. The first moment uses the corresponding differentiated geometric series. All comparisons driving the verdict are exact.

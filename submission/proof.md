# The sharp resolution scale for unlabeled rainbows

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Physics Commons PC-90374 / 19 December 2026 / Equal contributions as solvers

## 1. Result and relation to previous work

Let $d_N(g,h)$ be the maximum absolute difference between the two sorted lists of $N$ unsigned rainbow angles in radians, with multiplicities. Let
$$
  \mathcal R_N(\tau)=\sup_{d_N(g,h)\le\tau}\|n_g-n_h\|_{\infty,[0,1]}
$$
over exactly the profile class in [PC-90374](https://github.com/OpenRSI-Foundation/physics-commons/issues/3362). We prove:

**Sharp threshold.** For every nonnegative tolerance sequence,
$$
             \boxed{\quad \mathcal R_N(\tau_N)\longrightarrow0
            \quad\Longleftrightarrow\quad N\tau_N\longrightarrow0 .\quad}
$$
In fact for **every** $C>0$ we construct two admissible sequences whose physical indices stay a fixed positive distance apart, yet $d_N\le C/N$ whenever $N^2\ge M^5$, with $M=\lceil\max(30000,36000/C)\rceil$. They have the same moving grazing turn for each $N$, with rational limit in turns of the unfolded sequence.

**Irrational limits.** In contrast, along any subsequence with $N d_N$ bounded, if at least one of the two rotation numbers tends to an irrational, the physical index difference tends uniformly to zero. The rotation numbers need not agree at any finite stage. No bound on partial quotients is required.

[Denis Titov's earlier submission #3435](https://github.com/OpenRSI-Foundation/physics-commons/issues/3435) already answers the posted question affirmatively, even for vanishing total sorted error. We build on its moving differences and separation lemma, and on the optical transform in [our proposal](https://github.com/DelicateNorman/unlabeled-rainbow-angles/blob/30f655f55096bc700fdfbbbb799369aafcdc6091/proof.md). Our [review #3440](https://github.com/OpenRSI-Foundation/physics-commons/issues/3440) gives an interpolation check of the separation argument. The new issues are what happens at nonvanishing scaled maximum error and why an irrational limit precludes the obstruction. At this scale the cost of an optimal pairing need not vanish. Instead we obtain a bounded integer-valued function by taking primitives of signed arc endpoints, and use the level set of its essential maximum.

The counterexample is in §§3–4, independently of the positive proof. The limiting argument is in §§5–9. Only a complete list of angles is assumed. This is a ray-optics statement, with no claim of experimental observability.

\newpage

## 2. Optical facts and explicit constants

Set $A=16/9$. The holomorphic $g$ on $|s-1|<2$ is real on $[0,A]$, $g(A)=0$ and $|g'|\le10^{-3}$ throughout the disk. With optical radius $q$,
$$
 r_g(q)=q e^{g(q^2)}/\sqrt A,\qquad n_g(r_g(q))=\sqrt A e^{-g(q^2)}
 \quad(0\le q\le\sqrt A).
$$
The functions $g$ form a normal family by the derivative bound and normalization, and subsequential limits retain the constraints. Convergence locally uniformly implies uniform convergence of the physical index on $[0,1]$: the radii converge uniformly and their derivatives $e^{g(q^2)}(1+2q^2 g'(q^2))/\sqrt A$ have a common positive lower bound.

For $x=\cos^2 t$ define
$$
 \begin{aligned}
 F_g(x)&=2\int_0^1g'(x+(A-x)v^2)\,dv,\\
 T_g(t)&=\arccos(\cos t/\sqrt A)+\cos t\sqrt{A-x}\,F_g(x).
 \end{aligned}
$$
In **turns** set
$$
 y_p=\frac1\pi\min_{0\le t\le\pi/2}\{p T_g(t)-t\}
       =pa+e(p),\qquad a=T_g(0)/\pi,\qquad p\ge2 .
$$
The data in radians are $2\pi\|y_p\|$ for $p=2,\ldots,N+1$, where $\|\cdot\|$ is distance to the nearest integer. The stationary minima for fixed $p$ vary continuously under the preceding convergence.

Here and below the optical estimates follow the [optics note of #3435](https://github.com/DTitovAI/physics-commons-research/blob/08da3af63c1c1b43f64bc9db3ddf6025fcda6e1d/pc-90374-rainbow-recovery/optics.md). By convexity of the disk $|F_g|\le0.002$ there. On $0\le x\le1$ its first two derivatives are bounded by $0.002,0.004$ by Cauchy. The homogeneous turn has derivatives
$$
 \sin t/\sqrt{A-x},\qquad (A-1)\cos t/(A-x)^{3/2}.
$$

The correction changes these by less than $0.007,0.03$: use the product rule with $|x'|\le1$, $|x''|\le2$ and bounds $0.57,1.51$ on the first two derivatives of $\sqrt{A-x}$. Thus $0.34<T_g''<1.2$ up to $\pi/4$ and $T_g'>0.61$ thereafter. The unique minimizer $t_p$ solves $T_g'(t_p)=1/p$ before $\pi/4$.

\newpage

The envelope derivative is $e'(p)=(T_g(t_p)-T_g(0))/\pi$. Substituting $v=T_g'(t)$ in the turn difference gives $\int_0^{1/p}v/T_g''(t(v))\,dv$, where $t(v)$ is the inverse of $T_g'$ on the first segment. Since $t_p<3/p$ and $e(\infty)=0$, we get
$$
 \frac1{8p^2}\le e'(p)\le\frac1{2p^2},\qquad
 -\frac1{2p}\le e(p)\le-\frac1{8p}.
 \tag{1}
$$

For a fixed profile $e(p)$ is an odd analytic germ in $z=1/p$ near zero. Indeed the turn is even analytic at zero with $B=T_g''(0)>0$, so $t(z)$ is odd analytic and
$$
 \pi z e(1/z)=T_g(t(z))-T_g(0)-zt(z),\qquad
 e(p)=-c/p+O(p^{-3}),\quad c=\frac1{2\pi B}.
 \tag{2}
$$
Also $0.22<a<0.24$ and the ratio of any two leading coefficients $c$ is in $(0.9,1.1)$ by the above perturbation bounds at zero.

The germ and $a$ recover $g$. The derivative of the left side of (2) is $-t(z)$, so one recovers $T_g'$ and $T_g$ locally. Hence one gets $F_g$ near $x=1$ and by analyticity on the disk. The inverse formula needed below is
$$
  g(s)=-\frac{A-s}{\pi}\int_0^1
              \sqrt{\frac{1-v}{v}}\, F_g(s+(A-s)v)\,dv .
 \tag{3}
$$
Indeed $\sqrt{A-x}F_g(x)=\int_x^A g'(u)(u-x)^{-1/2}\,du$ on the real interval. Integrate against $(x-s)^{-1/2}$ from $s$ to $A$ and interchange the integrals; the inner integral is $\pi$. For any polynomial input $P$ in place of $F_g$, (3) gives a polynomial with transform exactly $P$: on each degree the forward operator on $g'$ scales $(A-s)^i$ by $2\int_0^1(1-v^2)^i\,dv>0$.

## 3. A drift and a perturbation preserving a prefix

Fix $C>0$ and choose
$$
 a_0=\frac{23}{100},\quad L=\min\{10^{-4},C/12000\},\quad
 M=\lceil 3/L\rceil,\qquad a_N=a_0+L/N .
$$
Use a linear profile
$$
 g_N(s)=H_N(s-A),\qquad
 H_N=\frac{\pi a_N-\arccos(3/4)}{2\sqrt{A-1}} .
$$
Thus the rotation is exactly $a_N$. The elementary bounds $0.7227<\arccos(3/4)<0.7228$ and $3.14159<\pi<3.14160$ give $|H_N|<0.0004$ (the cosine bounds follow by alternating Taylor sums).

\newpage

Let $u_{p,N}=\cos^2 t_p$ at the minimizer for $g_N$. Put
$$
 P_N(x)=(1-x)^2\prod_{p=2}^{M-1}(x-u_{p,N})^2,\qquad
 D=2(M-1),\qquad \lambda=\frac{10^{-5}}{(D+1)3^D}.
$$
Let $G_N$ be (3) applied to $P_N$, and $h_N=g_N+\lambda G_N$. All roots are in $[1/2,1]$, so throughout the complex disk $|P_N|\le3^D$, $|P_N'|\le D3^{D-1}$. Since $|A-s|<3$ there and the weight in (3) integrates to $\pi/2$,
$$
 |G_N'|\le(1+D)3^D/2 .
$$
Thus $h_N$ satisfies the full prior. Both profiles have rotation $a_N$. On $[0,1/4]$ the polynomial is at least $4^{-D}$, and it is nonnegative on $[0,A]$. By (3),
$$
 -G_N(0)=\frac1\pi\int_0^A\sqrt{(A-x)/x}\,P_N(x)\,dx
     \ \ge\ \frac{4^{-D}}{4\pi}.
$$
Consequently $n_{h_N}(0)-n_{g_N}(0)\ge \lambda 4^{-D}/(4\pi)$ since $n_{g_N}(0)>1$ and $e^s-1\ge s$. This is a positive constant depending on $C$, however small.

Write $e_N$ and $f_N$ for the two corrections in turns. On the full physical range the turn increases weakly, and at the first $M-2$ old minimizers it is unchanged. Thus $f_N(p)=e_N(p)$ there. For subsequent orders evaluate the increase at the old minimizer to obtain
$$
 0\le f_N(p)-e_N(p)
 \le\frac{4\lambda p}{3\pi} (1-u_{p,N})^2
 \le 40\lambda p^{-3}.
 \tag{4}
$$
We used $t_p<3/p$ and bounded all remaining factors by one. In particular the two small corrections are close to **third** order, without fitting any moving shifts after the perturbation.

## 4. Matching after folding

In this section work on the half interval $[0,1/2]$ in turns. Compare the $g_N$ list with an intermediate list using $h_N$ only through order $J=\lfloor N^{2/5}\rfloor$ and $g_N$ thereafter. The intermediate and $h_N$ lists have sorted maximum discrepancy at most $40\lambda(J+1)^{-3}=o(N^{-1})$: folding is 1-Lipschitz and sorting cannot raise a maximum matching cost, by uncrossing.

\newpage

Assume $N^2\ge M^5$, so $J\ge M$, $N>10^4$ and $NL\ge3M^{3/2}>100$. Put $v(p)=Lp/N+e_N(p)$. Each order $M\le p\le J$ moves in the interval of signed displacements from $v(p)$ to $v(p)+f_N(p)-e_N(p)$ about the grid point $pa_0$ modulo one. By (1) both endpoints are strictly inside $(-L/4,0)$: $1/(2M)\le L/6$ and $LJ^2/N\le L<1/8$. These intervals are disjoint for a given residue modulo 100. In fact even one step increases $v$ by at least $1/(8p(p+1))$, exceeding (4).

They are still pairwise disjoint after translation and folding. Different folded grid points are at least $1/100$ apart. Opposite residues at an interior folded point occupy opposite sides; at zero and a half-turn there is only one residue class each. Each movement is on an isometric branch of the fold.

**Common background.** For any one residue class consider $v(p)$ on that progression, starting with the first $p\ge R=\sqrt{N/(16L)}$ and ending at the last $p\le N+1$. Here $J<25\sqrt N\le R<N/40$. The first such $p$ is below $R+100\le1.04 R$, so $Lp^2/N<1/8$ and $v(p)<0$ by (1). The last has $p\ge N-98>0.99N$, so $v(p)\ge0.99L-1/(1.98N)>L/2$. Throughout this progression
$$
 0<v'(p)\le L/N+1/(2p^2)\le 9L/N .
$$
Thus every open subinterval of $(0,L/4)$ of length greater than $900L/N$ contains a displacement from that class. The factor 100 is the step in the progression.

To cover a negative movement interval at grid point $pa_0$, use **positive** displacements of the opposite class, centered at $-pa_0$. Folding gives the very same side, including at zero and the half-turn. Hence inside each folded movement interval every open gap of length greater than $900L/N$ contains an unchanged observation of both compared lists.

Each such interval contains the two alternative positions of just one moving observation, plus common copies. Sorting inside it shifts ranks by at most one across the common copies, and no copy outside has to move. Thus all sorted distances for this comparison are at most $900L/N$. In radians, including the discarded tail,
$$
 d_N(g_N,h_N)\le 2\pi(900L/N+40\lambda (J+1)^{-3})\le C/N
$$
since $N/(J+1)^3<1$, $40\lambda<0.001 L$ by $D+1\ge M\ge3/L$, and $2\pi(900.001)L<C/2$. This proves the counterexample. If $N\tau_N$ does not tend to zero, apply it on a subsequence with $N\tau_N\ge C>0$. This proves necessity for the threshold in §1.

**Why the drift matters.** A fixed rational rotation alone supplies no such background across an interval of positive length. The common drift $L/N$ both respects any prescribed positive error constant after sorting and sweeps an interval of length approaching $L$.

\newpage

## 5. Moving differences and bounded primitives

For the remaining claims suppose the physical index gap stays bounded below along a subsequence. Pass to limiting profiles $g,h$ with distinct indices. Use $a,e,c$ as in (2) for $g$ and $b,f,d$ for $h$. Subscript $N$ denotes the corresponding moving quantities. Write $z_q=qb+f(q)$ for the second sequence. Use odd extensions in the indices, $y_{-p}=-y_p$ and likewise for $z$.

Let $S_v$ translate a measure forward by $v$ on the unit circle, and $D_v=1-S_v$. For $g$ write $\mu_M(g)=\sum_{2\le |p|\le M}\delta_{y_p}$. We describe a mass-zero functional on smooth periodic $\phi$ by a primitive $H$ with action $\int H\phi'$. Thus $\delta_t-\delta_s$ is represented by the oriented interval from $s$ to $t$, positive for increasing real lifts. Changing lifts alters at most a constant. All integrals on the unit circle use length measure.

Following [#3435, §2](https://github.com/DTitovAI/physics-commons-research/blob/08da3af63c1c1b43f64bc9db3ddf6025fcda6e1d/pc-90374-rainbow-recovery/proof.md), write
$$
 \begin{aligned}
 E_M(g)&=\delta_{y_{-M}}-\delta_{y_M+a},\\
 D_a\mu_M(g)-E_M(g)
 &=\delta_{y_2}-\delta_{y_{-2}+a}
    +\sum_p(\delta_{y_p}-\delta_{y_{p-1}+a}),
 \end{aligned}
 \tag{5}
$$
where the sum is over $-M+1\le p\le -2$ and $3\le p\le M$. Each summand is represented by the indicator of the interval
$$
 I_p^g=[pa+e(p-1),\,pa+e(p)]
$$
up to null endpoints. Both tails have positive lengths comparable to $|p|^{-2}$, uniformly by (1). The right side therefore converges to a functional $L_g$ with an integer-valued $L^1$ primitive: almost every point lies in only finitely many of these intervals. The same limit works on the moving profiles with $M=N+1$, using their **own** shifts first. Indeed fix finitely many terms by continuity, then use the uniform summable tail.

Extract limits $E_g^*,E_h^*$ of the two moving endpoint pairs on the circle. The functional
$$
 \Lambda_N=D_{a_N}D_{b_N}
       \big(\mu_{N+1}(g_N)-\mu_{N+1}(h_N)\big)
$$
therefore tends on each smooth test function to
$$
 \Lambda=D_b(L_g+E_g^*)-D_a(L_h+E_h^*).
 \tag{6}
$$
The extra moving translations commute with the limit by the same finite-prefix argument. The displayed combination has an integer-valued integrable primitive $H$, up to our choice of constant.

\newpage

**Two ways to control the primitive.** If the total sorted discrepancy in radians tends to zero, matching the two signed copies at every folded angle gives $\Lambda=0$ (the bound for each $N$ is the total discrepancy times $4\|\phi'\|_\infty/\pi$). Thus $H$ is constant a.e.

Now suppose only $Nd_N\le C_*$, and $a$ is irrational, interchanging profiles if necessary. In this case
$$
              N^{-1}\mu_{N+1}(g_N)\ \longrightarrow\ 2\,dx
$$
weakly. Indeed at each fixed nonzero integer Fourier frequency the geometric sum for $p a_N$ is bounded independently of $N$ eventually, since the limiting denominator is nonzero. The corrections contribute $O(\log N)$ by (1). Use trigonometric approximation for continuous functions.

Pair the signed copies along shortest arcs of length at most $C_*/(2\pi N)$. For each of the four translates in $\Lambda_N$ bound the change of $\phi$ along an arc by this length times the absolute derivative at its starting point plus the length times the modulus of continuity of $\phi'$ on that scale. The starting points, even after moving translations, have the preceding weak limit after normalization. Therefore
$$
 |\Lambda(\phi)|\le \frac{4C_*}{\pi}\int |\phi'| .
$$
This implies $H\in L^\infty$: for any smooth $\psi$ take $\phi'=\psi-\int\psi$. Then $|\int (H-\int H)\psi|\le(8C_*/\pi)\int|\psi|$, giving the assertion by smooth approximation or convolution. It is critical here that the bound is by the **integral**, not the supremum of $|\phi'|$.

## 6. An obstruction to boundedness

Take an irrational $a$, choose reduced approximants $A_0/Q$ with $|a-A_0/Q|\le Q^{-2}$ and $Q\to\infty$, and put $P=\lfloor Q/4\rfloor$. For $0<|m|\le 2P$,
$$
 \|ma\|\ge 1/Q-2P/Q^2\ge 1/(10P)
 \tag{7}
$$
eventually. In any interval of $O(P)$ consecutive integers, only $O(1)$ values can send $ma$ into a given arc of length $O(1/P)$, by splitting into blocks. The spacing in the single block $[P,2P]$ is independent of any longer cutoff.

We use the following lemma. Let $H$ be a finite integer step function plus finitely many series of signed interval indicators indexed by positive or signed integers $q$ of large magnitude. Allow repeated copies, with at most a constant number per index. Suppose lengths are $\le C_1 |q|^{-r}$, $r\ge2$. Among them distinguish one positive interval $I_p$ for each large positive $p$ in a fixed arithmetic progression of positive density. For $P\le p\le2P$ assume it is within $C_2/P$ of $pa$ and has length at least $c_1/P^r$.

\newpage

**Lemma.** If, for every fixed $0<\delta<1$ and $K>2$, only $o(P)$ of these distinguished intervals meet the **interior** of a negative interval in positive length with $\delta P\le |q|\le KP$, along (7), then $H$ cannot be essentially bounded.

**Proof.** Suppose it is bounded. It is integer-valued a.e. by summability. Its essential maximum $m$ occurs on a set of positive measure $\alpha$. Truncate the representation at $|q|\le B$ for a fixed large $B$. The truncated step function equals $m$ on a finite union $U$ of intervals of measure at least $\alpha-O(B^{1-r})$: outside the union of the omitted intervals the functions agree. Endpoints are immaterial.

By equidistribution of $pa$ along the prescribed progression, for all large $P$ at least $\rho P$ distinguished intervals lie **entirely** in $U$, where $\rho>0$ depends on $\alpha$ and the progression but not on $B$ once sufficiently large. To see this, first shrink finitely many intervals of $U$ slightly to retain measure at least $\alpha/2$, then use the $C_2/P$ bound. Equidistribution on the moving block follows by subtracting prefix counts (or by geometric sums).

By (7), any arc of length $l$ can meet at most $C_3(Pl+1)$ distinguished intervals, by expanding it by $C_2/P$ at both ends. In particular the overlap multiplicity of the distinguished intervals themselves is bounded independently of $K$. Negative intervals with $B<|q|<\delta P$ can therefore exclude at most
$$
              O(P B^{1-r}+\delta P)
$$
distinguished indices. Choose $B$ sufficiently large, then $\delta$ sufficiently small to lose fewer than $\rho P/3$.

For any fixed $K>2$ the middle range loses only $o(P)$ more. The remaining distinguished intervals have union of measure at least $\rho' P^{1-r}$ for some $\rho'>0$ independent of $K$, by bounded overlap. But the union of all negative intervals with $|q|>KP$ has measure $O((KP)^{1-r})$. Fix $K$ so large that this is strictly smaller. For large $P$ the truncated maximum $m$ is then exceeded on a set of positive measure, a contradiction.

For applications we may work modulo additive constants in a primitive, taking an integer-valued representative. Different $L^1$ primitives of the same functional on smooth derivatives differ only by a constant a.e.

\newpage

## 7. Which intervals can intersect?

Here is the needed form of Titov's [separation lemma](https://github.com/DTitovAI/physics-commons-research/blob/08da3af63c1c1b43f64bc9db3ddf6025fcda6e1d/pc-90374-rainbow-recovery/separation.md). We give the interpolation proof from our review, with (7) so that the spacing constant on the distinguished block does not depend on $K$.

Take fixed limiting sequences as in (2), $a$ irrational, and $p\in[P,2P]$, $\delta P\le |q|\le KP$. Among pairings with both projections injective satisfying
$$
 \|pa-qb+e(p)-f(q)\|\le C_4/P^2
 \tag{8}
$$
all but $o(P)$ satisfy
$$
                    pa-qb\in\mathbb Z,\qquad dp=cq .
 \tag{9}
$$
All constants in this section may depend on fixed $\delta,K,C_4$. The subsequence of scales in (7) is unchanged.

If there are $\gg P$ exceptions on a subsequence, sort these by $q$. A bounded positive gap $h_0$ recurs $\gg P$ times after taking a subsequence: the total of the gaps is at most $2KP$, so at least half are bounded, and one can discard any gap across zero. For the corresponding gaps $l$ between the two positive $p$ indices, subtraction gives $\|la-h_0 b\|=O(1/P)$. Since $|l|\le P$, (7) leaves only boundedly many choices at each scale. Pick one nonzero $l=l_P$ occurring for $\gg P$ distinct $p$.

Let $v$ represent $la-h_0 b$ near zero. Subtraction in (8) using (2) gives
$$
 v+\frac{cl}{p(p+l)}-\frac{d h_0}{q(q+h_0)}=O(P^{-2}).
$$
There is no integer ambiguity since every term tends to zero. Therefore $v p(p+l)+cl=O(1)$ on $\gg P$ integers $p$ in the block. For any quadratic with this property, the coefficients of $p^2,p,1$ are respectively $O(P^{-2}),O(P^{-1}),O(1)$: interpolate at three of these points with pairwise gaps $\gg P$, in variable $p/P$. In particular $l$ is bounded. On a subsequence $l$ is fixed and $la-h_0 b\in\mathbb Z$.

Return to all the exceptions there. The integers $R=h_0 p-lq=O(P)$ have $\|Ra\|=O(1/P)$ by (8). Only boundedly many values occur by (7), so some $R$ occurs $\gg P$ times. For these pairs the small representative $w$ of $pa-qb$ is the same: $h_0w\equiv Ra$ modulo one and $w=O(1/P)$. Multiplying the original estimate by $lpq$ gives
$$
 h_0w p^2+(-Rw-ch_0+dl)p+cR=O(1).
$$
Hence $R$ is bounded, $w=O(P^{-2})$ and $ch_0=dl$. Irrationality forces $R=0$ eventually, then $w=0$. These pairs satisfy (9), a contradiction.

\newpage

**Removing the assignment requirement.** For counting distinguished $p$ having at least one match, select one such $q$ per $p$. Each $q$ can occur only boundedly many times, since $pa$ must lie in an arc of length $O(1/P)$ by (8), and (7) applies. Thus we may split into boundedly many injective pairings by numbering occurrences of each $q$. In particular, if counting $p$ with a match violating (9), choose a violating one; there are $o(P)$ such $p$.

**Fixed shift on the same rotation.** If
$$
 \|(p-q)a-v_0+e(p)-e(q)\|\le C_4/P^2
 \tag{10}
$$
for fixed $v_0$, then except for $o(P)$ possible $p$ every such match has $p-q=k$ with $ka=v_0$ modulo one. Indeed $k=O(P)$ has $\|ka-v_0\|=O(1/P)$, giving boundedly many choices by (7). If one inexact choice recurs $\gg P$ times, write $w$ for the small representative. Interpolate $wp(p-k)+ck=O(1)$ to get $k=O(1)$ and $w=O(P^{-2})$, impossible for inexact choices among a finite set. This includes opposite signs of the indices. A fixed exact $k$ is unique when it exists.

## 8. Rigidity at an irrational limit

Suppose $a$ irrational and $Nd_N$ bounded. By (5)–(6), apart from a finite integer step function, the bounded primitive $H$ has positive copies $I_p^g$, $I_q^h+a$ and negative copies $I_p^g+b$, $I_q^h$. Here and below intervals also have negative-index copies. Distinguish positive-index $I_p^g$.

Consider the subgroup of $\mathbb Z^2$ satisfying (9). It is either trivial or generated by $(L_0,D_0)$ with both entries positive, since the slope is fixed and positive. If it is trivial take all positive $p$. If $L_0>1$ take $p\equiv1\pmod {L_0}$. In either case there is no exact pair (9) for the chosen $p$.

In the middle range of §6, intersection with $I_q^h$ requires (8) by the interval lengths. By §7 this happens for $o(P)$ distinguished indices. Intersection with $I_q^g+b$ requires (10) with $v_0=b$, so apart from $o(P)$ indices only a fixed exact offset can occur. Such an offset is nonzero since $0<b<1$. For large $P$ this gives positive $q=p-k$, and the two intervals after alignment have displacement ranges
$$
                    [e(p-1),e(p)],\qquad [e(q-1),e(q)].
$$
For distinct indices they have disjoint interiors by (1), with no wrap ambiguity because both are small and negative. Thus neither negative type prevents the contradiction of §6 with $r=2$.

\newpage

It follows that the generator exists and $L_0=1$. The constraint $0.9<c/d=L_0/D_0<1.1$ forces $D_0=1$. Thus $a=b$ modulo one, hence exactly by the range in §2, and $c=d$.

**Higher orders.** If the germs differ, for some odd $r\ge3$ we have
$$
 e(p)-f(p)=A_r p^{-r}+O(|p|^{-r-2}),\qquad A_r\ne0 .
$$
Return to the **fixed limiting** profiles. The undifferenced $\mu_M(g)-\mu_M(h)$ converge on smooth tests to a functional $U$ represented by the sum of the oriented intervals
$$
             [pa+f(p),\,pa+e(p)],\qquad |p|\ge2 .
$$
Their absolute lengths are summable. Also $E_M(g)-E_M(h)\to0$, since each endpoint has a partner at distance $O(M^{-r})$. Subtracting (5) gives $L_g-L_h=D_a U$. Hence
$$
          \Lambda=D_a^2 U+D_a(E_g^*-E_h^*).
$$
The stars here must be retained: the original shifts could differ for finite $N$.

Multiply by the sign of $A_r$. A primitive, still essentially bounded, consists of a finite step function and the indicated short arcs with translates by $ka$ of weights $1,-2,1$ for $k=0,1,2$, respectively, accounting also for the orientation and overall sign. Distinguish the unshifted arcs with large positive $p$. They are positive with length comparable to $p^{-r}$.

For the middle range in §6, intersection with the copy at $q$ shifted by $ka$ requires (10) with $v_0=ka$, by using the two endpoints defined by $e$ and the $O(P^{-r})$ lengths. Except for $o(P)$ distinguished indices it requires $q=p-k$. At $k=0$ this is the same positive arc. At $k=1,2$ the corresponding endpoints are separated by
$$
            e(p)-e(p-k)=ck/p^2+O(P^{-3})
$$
in the aligned lifts, which exceeds the sum of the two lengths for large $P$. No negative interval then meets the distinguished one. This contradicts §6 at exponent $r$. Consequently the germs coincide. Section 2 now gives $g=h$, proving the irrational-limit assertion by contradiction.

\newpage

## 9. Vanishing total error and the uniform assertion

We finish the positive implication, including [Titov's vanishing-total-error result](https://github.com/OpenRSI-Foundation/physics-commons/issues/3435). If the sum of absolute sorted differences tends to zero, §5 gives $\Lambda=0$. For an irrational limit the proof of §8 used only boundedness of a primitive once the limits were taken, so it applies here as well, without any bound on $Nd_N$.

For two rational limits we give the grid argument of [#3435, §5](https://github.com/DTitovAI/physics-commons-research/blob/08da3af63c1c1b43f64bc9db3ddf6025fcda6e1d/pc-90374-rainbow-recovery/proof.md). Let $\Gamma$ be the finite circle subgroup generated by $a,b$. For the fixed limiting profiles take auxiliary $M$ tending to infinity through multiples of the group order. The outer atoms of $E_M(g),E_M(h)$ then tend to grid points. By (5)–(6), the two infinite signed lists obtained by applying $D_aD_b$ to the respective atom sequences agree off $\Gamma$, except possibly at the finitely many atoms of
$$
                D_b E_g^*-D_a E_h^* .
$$
Indeed on every compact subarc off $\Gamma$ each list stabilizes, since all displacements tend to zero, and smooth tests there distinguish all the atoms.

Take equal, sufficiently short open intervals immediately to the left of each grid point. First cut the tails where displacements are smaller in magnitude than a quarter of the grid spacing. Then shrink the intervals past all off-grid prefix atoms and exceptions. Atoms on the grid are excluded. Only positive-index tails can contribute, by (1) and oddness.

Each displacement in that range occurs at most once per profile before differencing. Its signed pattern on the grid after differencing is a translate of
$$
             \delta_0-\delta_a-\delta_b+\delta_{a+b},
$$
nonzero since neither $a$ nor $b$ vanishes modulo one. Thus the two sets of displacements agree. The two strictly increasing sequences have matching tails: $e(p)=f(p+k)$ for some fixed integer $k$ and all large $p$. Comparing coefficients at orders one and two in $1/p$ gives $c=d$ and $dk=0$. So $k=0$ and the analytic germs agree. The positive copy at $pa$ requires $p(a-b)\in\{0,a+b\}$ modulo one for all large $p$. All elements of the group generated by $a-b$ recur, so its order is at most two. As $|a-b|<0.02$, we have $a=b$. Again §2 contradicts distinct limiting indices.

Finally, if $N\tau_N\to0$ but $\mathcal R_N(\tau_N)$ fails to go to zero, choose admissible pairs with gap bounded below by a common positive number on a subsequence and discrepancy at most $\tau_N$. The total discrepancy is at most $N\tau_N$, contradicting what we have just proved. This includes every $N^{-1-\epsilon}$ of PC-90374. Together with §4 it proves the equivalence.

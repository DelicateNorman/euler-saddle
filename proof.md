# How far can an Euler cell move from its orbit?

**A sharp conservation benchmark, and growth along actual trajectories**

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
Equal contributions / 26 December 2026 / Newly posed problem

## 1. The question is about a coefficient

Use probability area $d\mu=dx\,dy/(2\pi)^2$ on the square torus of periods $2\pi$. For real, smooth, mean-zero vorticity write
$$
   G=(-\Delta)^{-1},\quad u=\nabla^\perp G\omega,\quad
   \nabla^\perp=(\partial_y,-\partial_x),\quad
   \omega_t+u\cdot\nabla\omega=0.
$$
In particular the velocity has zero spatial mean. Write
$$
 H=\cos x+\cos y,\qquad V=\cos x-\cos y,\qquad
 d(w)=\min_{\xi,\eta}\|w-H(x-\xi,y-\eta)\|_2 .
$$
For $0<\epsilon<1/2$ put
$$
 D_\epsilon=\epsilon^{2/3}\log^{1/3}(1/\epsilon),\qquad
 M(\epsilon)=\sup\{d(\omega(t)):t\ge0,\ d(\omega(0))\le\epsilon\}.
$$
The supremum is over genuine smooth Euler solutions, with no bound imposed on their higher norms.

**Question.** Is $\displaystyle\limsup_{\epsilon\downarrow0}M(\epsilon)/D_\epsilon=2^{1/3}$?

**Results for review.** We prove positive growth on this scale, the sharp upper coefficient $2^{1/3}$ for the relaxation using energy and the full vorticity distribution, and a necessary initial concentration condition for attaining that coefficient dynamically. Without such concentration the coefficient is at most $2^{-1/3}$. In the shear case of [1, §5.4] we also obtain the order $\epsilon^{4/5}$ along smooth trajectories. We do not establish the optimal dynamical coefficient in either case.

The closest source [1] asks about the **orders** on trajectories. The coefficient above and the equality question are our formulation. Both translations are minimized out; this is different from fixed-phase stability.

\newpage

## 2. The energy space away from the first shell

Write $P$ for orthogonal projection onto the four modes of $-\Delta$ with eigenvalue one, $w=p+r$ with $p=Pw$, and
$$
       A=I-G,\qquad \|r\|_A^2=\langle r,Ar\rangle .
$$
On the mean-zero high modes $1/2\le A\le1$. On the first shell it is zero. The vorticity distribution and energy $\langle w,Gw\rangle/2$ are conserved. Hence along any trajectory starting at distance at most $\epsilon$,
$$
    \|r\|_A\le\epsilon,\qquad
    \|r\|_2\le\sqrt2\,\epsilon,\qquad
    \|p\|_2=1+O(\epsilon).
$$
The same holds for any bounded mean-zero pair $f,g$ with $d(f)\le\epsilon$, identical value laws under $\mu$, and equal energies. Call the supremum of $d(g)$ over these pairs $S(\epsilon)$. We have $M\le S$.

After translating and interchanging axes for $g$, write $Pg=aH+bV$, $a\ge b\ge0$. Thus
$$
 a^2+b^2=1+O(\epsilon),\qquad
 d(g)^2=(a-1)^2+b^2+\|g-Pg\|_2^2.
$$
Always $b=o(1)$ as $\epsilon\to0$. Otherwise pass to a convergent subsequence of coefficients. The limiting first-shell function must have the law of $H$, by convergence in probability and equality of the two laws at each step. Its maximum is $2a$ so $a\to1$, forcing $b\to0$. This argument needs no uniform bound on the sup norms of $f,g$. In particular
$$
                          |a-1|=O(\epsilon+b^2).
$$

For the dynamics let $D_p=\nabla^\perp p\cdot\nabla$. Since $u\cdot\nabla G\omega=0$, the exact equation is $\omega_t=-u\cdot\nabla Ar$. For any fixed smooth test $Z$,
$$
           \frac{d}{dt}\langle\omega,Z\rangle
                   =\langle Ar,u\cdot\nabla Z\rangle.          \tag{1}
$$
In particular every first-shell coefficient has speed $O(\epsilon)$. Here $\|u\|_2=O(1)$ and $\|Ar\|_2\le\epsilon$.

\newpage

## 3. Splitting the two saddle values

Put $W_s=H+sV$, $0<s<1/8$, $L_s=\log(1/s)$. Denote its cumulative distribution function by $F_s$, density by $\rho_s$ and quantile by $Q_s$. Use index zero for $H$. The key profile is
$$
  B(z)=\tfrac12\big[(z+2)\log|z+2|+(z-2)\log|z-2|\big]-z\log|z|,
$$
taking $0\log0=0$. Uniformly on compact sets,
$$
     \frac{\pi^2}{s}\big[F_0(sz)-F_s(sz)\big]\to B(z).       \tag{2}
$$

Here is a derivation including estimates for the tails. Write $x=u+v,\ y=u-v$ with $u,v$ independent uniform angles: the torus homomorphism preserves Haar probability. Then
$$
         W_s=2(\cos u\cos v-s\sin u\sin v).
$$
Conditional on $u$ this has an arcsine density. With $q=|t|/2<1$, setting $r=|\cos u|$ gives
$$
 \pi^2\rho_s(t)=\int_{\{0<r<1:\ s^2+(1-s^2)r^2>q^2\}}
          \frac{dr}{\sqrt{1-r^2}\sqrt{s^2-q^2+(1-s^2)r^2}} .
$$
This is also [1, eq. 4.10]. Put
$$
 J(m)=\int_0^{\pi/2}(\sin^2 z+m\cos^2 z)^{-1/2}dz .
$$
Then
$$
 \pi^2\rho_s(t)=\frac1{\sqrt{1-\min(s^2,q^2)}}\,
       J\left(\frac{|q^2-s^2|}{1-\min(s^2,q^2)}\right).
$$
For $q<s$ set $r=\sin z$; for $q>s$ set $r^2=m+(1-m)\sin^2 z$ with the displayed argument $m$. We use
$$
 J(m)=\log(1/\sqrt m)+C_0+o(1),\quad
 |J'(m)|\le C/m\quad (0<m\le1),
$$
where the expansion is at zero. Subtract $(z^2+m)^{-1/2}$ from the integrand on $[0,1]$. The difference is dominated by $Cz$, from the Taylor bounds on the squared trigonometric functions. Integrate the model explicitly; the derivative bound follows by integrating $C(z^2+m)^{-3/2}$.

\newpage

## 4. A quantile asymptotic

At $t=sz$ the difference $\pi^2(\rho_0-\rho_s)$ tends locally in $L^1(dz)$ to
$$
 B'(z)=\tfrac12\log|z^2-4|-\log|z|.
$$
Indeed the only singularities to dominate in §3 are integrable logarithms at $0,\pm2$; multiplying $L_s$ by an $O(s^2)$ prefactor difference gives $o(1)$. Both densities divided by $L_s$ converge locally in $L^1$ to $1/\pi^2$. Integration from zero, using symmetry, proves (2).

For $4s\le t<2$ the density difference is bounded by $Cs^2/t^2$: the two arguments of $J$ are comparable to $t^2$ and within $Cs^2$, and the prefactor error is $O(s^2)$ times $O(\log(4/t))$. Integrating from 2 gives
$$
       |F_0(t)-F_s(t)|\le C\min(s,s^2/|t|)
$$
on the whole range, by (2) and symmetry. Put $\Delta_s(t)=Q_s(F_0(t))-t$. Its magnitude is at most $2s$ by the pointwise coupling. On the interval between these two values the density $\rho_s$ is bounded below by $c\log(4/(s+|t|))$ by §3 (and a positive constant away from zero). Consequently
$$
       |\Delta_s(t)|\le C\frac{\min(s,s^2/|t|)}{\log(4/(s+|t|))}.
$$
For fixed $z\ne0,\pm2$, the mean value theorem now gives
$$
                     (L_s/s)\Delta_s(sz)\to B(z).
$$

Write $d_s^2=\int\Delta_s(t)^2\rho_0(t)\,dt$, the squared distance of the two value laws in quadratic transport. Then
$$
       \frac{L_s}{s^3}d_s^2\to
                     \frac1{\pi^2}\int_{\mathbb R}B^2\,dz=\frac43 .    \tag{3}
$$
Indeed on $|t|\le\sqrt s$ the scaled integrand after $t=sz$ is dominated by $C\min(1,|z|^{-2})(1+|\log|z||)$, and the remaining scaled integral is $O(L_s s^{1/2})$ by the two density bounds. In particular the cost concentrates at $|t|=O(s)$, in the sense of tightness after scaling.

\newpage

## 5. The constant and a pair matching the conservation laws

To evaluate (3), use $\widehat f(k)=\int e^{-ikz}f(z)\,dz$. In distributions the second derivative of $B$ is the centered second difference (with factor $1/2$) of $\mathrm{pv}(1/z)$. The latter has Fourier transform $-i\pi\operatorname{sgn}k$ by the Dirichlet integral. Since $B\in L^2$ (it is continuous with $O(1/|z|)$ tails), its transform away from zero determines its norm. Thus
$$
 \int B^2=\pi\int_0^\infty\frac{(1-\cos(2k))^2}{k^4}\,dk
          =4\pi\int_0^\infty\left(\frac{\sin k}{k}\right)^4dk
          =4\pi^2/3 .
$$
For the last integral apply Plancherel to the convolution of two indicators of $[-1,1]$.

For $0\le\tau\le1$, put $Q=(1-\tau)Q_0+\tau Q_s$. Take
$$
           f=Q(F_0(H)),\qquad g=Q(F_s(W_s)).
$$
These bounded mean-zero fields have the same law. Their differences from $H,W_s$ respectively are $\tau e_0,-(1-\tau)e_1$, where $e_0,e_1$ are the quantile difference $Q_s-Q_0$ evaluated at the respective uniform ranks. Both have norm $d_s$. Both divided by $d_s$ converge weakly to zero: by §4 all but arbitrarily little squared mass lies on ranks $|Q_0|\le Rs$ for large fixed $R$, a set of probability tending to zero. Use absolute continuity of the integral of any fixed squared test function on sets of small measure.

By compactness of $G$, $\langle e_i,Ae_i\rangle=(1+o(1))d_s^2$. Equal energy is equivalent to equal $A$-quadratic form since the enstrophies agree. Choose $\tau$ so that
$$
        \tau\|e_0\|_A=(1-\tau)\|e_1\|_A .
$$
Then $\tau\to1/2$, $d(f)\le(1/2+o(1))d_s$ and $d(g)=s+o(s)$. For $s=cD_\epsilon$, (3) gives $d_s/\epsilon\to\sqrt{2c^3}$. Every $0<c<2^{1/3}$ is therefore achievable for the relaxation for all sufficiently small $\epsilon$.

\newpage

## 6. Sharp upper bound from localized tests

Translate $f$ to its closest phase, $\|f-H\|_2\le\epsilon$. Align $g$ independently as in §2. To test the upper bound it suffices to take a sequence with $b\ge cD_\epsilon$ for fixed $c>0$; otherwise pass to a subsequence or use §2 directly. Put $s=b/a$ so $Pg=aW_s$, $s\sim b$, $a=1+O(\epsilon+s^2)$ and $d(g)\sim s$. For every fixed smooth compactly supported $\xi$ choose a primitive $\Phi_s$ with $\Phi_s'(t)=\xi(t/s)$. By (2) and integration by parts,
$$
 \int[\Phi_s(aW_s)-\Phi_s(H)]\,d\mu
        =\frac{s^2}{\pi^2}\int B(z)\xi(z)\,dz+o(s^2).
$$
Indeed replacing $W_s$ by $aW_s$ costs $O(|a-1|s)$ on a set of mass $O(sL_s)$, and $|a-1|L_s=o(1)$. The norms of both tests $\xi(H/s)$ and $\xi(aW_s/s)$ are
$$
             (1+o(1))\sqrt{sL_s}\,\|\xi\|_{L^2(\mathbb R)}/\pi
$$
for nonzero $\xi$, by §4. After normalization these tests are weakly null by their shrinking supports. On high modes $A^{-1/2}$ differs from the identity by a compact operator, and the first shell and constants have finite rank. Hence the second test paired with $g-Pg$ costs at most $(1+o(1))\epsilon$ times its norm, by the $A$-bound. The first test paired with $f-H$ costs at most $\epsilon$ times its norm.

Apply Taylor to both perturbations, using the equality of the integrals of $\Phi_s(f)$ and $\Phi_s(g)$. The combined error is $O_\xi(\epsilon^2/s)=o(s^2)$ since $s\gtrsim D_\epsilon$. Thus
$$
 \frac{s^2}{\pi^2}\left|\int B\xi\right|
    \le(2+o(1))\epsilon\sqrt{sL_s}\|\xi\|_2/\pi+o(s^2).
$$
Take a subsequence attaining the upper limit, and approximate $B$ in $L^2$ by fixed smooth compactly supported tests. This gives $\limsup s^{3/2}/(\epsilon\sqrt{L_s})\le2\pi/\|B\|_2=\sqrt3$. Since $L_s\le(2/3+o(1))\log(1/\epsilon)$ this proves
$$
                   S(\epsilon)/D_\epsilon\longrightarrow 2^{1/3}. \tag{4}
$$

\newpage

## 7. A necessary condition for dynamic saturation

For any sequence in §6 with $d(g)/D_\epsilon\to2^{1/3}$ we must have
$$
 \lim_{R\to\infty}\liminf_{\epsilon\downarrow0}
     \frac1{\epsilon^2}\int_{|H|\le R D_\epsilon}|f-H|^2\,d\mu=1 .    \tag{5}
$$
The inner limit inferior here is along the sequence, after aligning the initial phase. Indeed if the limit were below one, pass diagonally to a subsequence on which these integrals are bounded by $\theta^2\epsilon^2$, $\theta<1$, for all fixed $R$ eventually. The first test in §6 sees at most $\theta\epsilon$ times its norm, since $s/D_\epsilon$ is bounded. This replaces 2 there by $1+\theta$, a strict loss.

In particular, if the squares $|(f-H)/\epsilon|^2$ are uniformly integrable, the first term is negligible and the same proof with 1 instead of 2 gives
$$
                  \limsup d(g)/D_\epsilon\le 2^{-1/3}.            \tag{6}
$$
For a sequence relevant to this bound we already know $s=O(D_\epsilon)$ by (4). Uniform integrability holds, for instance, for perturbations of order $\epsilon$ in $L^p$ with fixed $p>2$. This does not assume that the vorticities themselves are small; it concerns their differences from the aligned cell.

One can strengthen (5) to concentration in any fixed neighborhood of the two saddle points. On the complement, the portion of the support of each initial test has area $O_\xi(s)$ by regularity of the zero level away from the saddles. Its test norm there is $o(\sqrt{sL_s})$. Use Cauchy–Schwarz on the complement and repeat the strict loss argument in the neighborhood.

These are one-way implications. Concentration near the saddles need not generate growth. Conversely, the growth construction below uses one fixed smooth direction of perturbation and proves only a positive coefficient. The time needed even for a fixed positive coefficient is at least of order $D_\epsilon/\epsilon$, since the projection moves at speed $O(\epsilon)$ and the high-mode error stays $O(\epsilon)$.

\newpage

## 8. A test for the flow near a split saddle

We will force growth of the coefficient of $V$. Impose the symmetry $\omega(-x,-y)=\omega(x,y)$, preserved by the equation since this is a rotation. Thus $P\omega=aH+bV$ in the original coordinates. In this section $a,b$ are parameters, with $|a-1|+|b|\le 2d$, $0<d\ll1$. We need a smooth test $F$ depending on these parameters. Use the coordinates of §3 and put
$$
 R=\cos u,\quad S=\cos v,\quad p=\sin u,\quad q=\sin v,\quad
 J=aRS-bpq=(aH+bV)/2 .
$$
Set $D=D_{aH+bV}$. Its coordinate velocities are
$$
          Du=aR q+b pS,\qquad Dv=-a pS-b R q.
$$
In particular $DJ=0$ and $V=-2pq$. At $a=1,b=0$ the formal identity
$$
        D_H F_*=V,\qquad F_*=\log|R|-\log|S|
$$
suggests the test. This $F_*$ is in $L^2$ and has zero mean and no first-shell component. The identity holds distributionally: regularize each logarithm as below, then its differentiated term is bounded and converges almost everywhere.

The goal is to follow the changing first shell while retaining all of
$$
 \begin{aligned}
  &F\to F_*\text{ in }L^2,\quad PF=0,\qquad
    \|DF-aV\|_2\le C\sqrt{d/\log(1/d)},\\
  &\|\nabla F\|_4+\|\partial_aF\|_2+\|\partial_bF\|_2\le C/d .  
 \end{aligned}\tag{7}
$$
Convergence is uniform in the indicated parameters. Merely truncating the two individual logarithms does not give the small error in (7) by the naive estimate. We will use $\log|J|$ to trade between two local formulas, distributing the transition over a growing range of logarithmic ratios.

\newpage

## 9. Constructing the test

Let $l=\log(1/d)$, $\eta=d^{5/4}$, and take
$$
 X=\tfrac12\log(R^2+\eta^2),\quad Y=\tfrac12\log(S^2+\eta^2),\quad
 Z=\tfrac12\log(J^2+d^2).
$$
Choose a smooth $\chi$ bounded by one in absolute value, equal to $-1$ up to $-1$, and 1 from 1 onwards. Set
$$
       z=4(X-Y)/l,\qquad F=X-Y+\chi(z)(X+Y-Z).
$$
All functions used in $F$ are well defined on the original torus. For instance adding $2\pi$ to $x$ shifts both half-angle coordinates by $\pi$. Translation by $(\pi,\pi)$ preserves $F$, proving $PF=0$. Subtracting its mean is unnecessary.

On the support of $1+\chi$, $\sqrt{S^2+\eta^2}/\sqrt{R^2+\eta^2}\le d^{-1/4}$. Thus
$$
 DX=-apq\frac{R^2}{R^2+\eta^2}-bp^2\frac{RS}{R^2+\eta^2}
$$
differs from $-apq$ there by $O(\eta^2/(R^2+\eta^2)+d^{3/4})$. On the support of $1-\chi$ the reverse ratio has the same bound and
$$
 DY=apq\frac{S^2}{S^2+\eta^2}+bq^2\frac{RS}{S^2+\eta^2}
$$
differs from $apq$ by the analogous error. The cutoff fractions with numerator $\eta^2$ have $L^2$ norm $O(\sqrt\eta)$ by integration near simple zeros. Since $DZ=0$, these estimates control the part of $DF$ with $\chi$ frozen, namely $(1+\chi)DX-(1-\chi)DY$, up to $O(\sqrt\eta+d^{3/4})$ in $L^2$ from the target $aV$.

Where $\chi'$ is active, **both** ratios satisfy the bound. Hence $|Dz|\le C/l$. The remaining term is at most $C|X+Y-Z|/l$. It is this divisor $l$ that recovers the logarithmic factor in the dynamical growth estimate.

\newpage

## 10. Bounding the interpolation error

We claim
$$
                        \|X+Y-Z\|_2\le C\sqrt{dl}.
$$
Replacing $X,Y$ by the unregularized logarithms costs $O(\sqrt\eta)$, by scaling the integral near each zero and using square integrability of $\log(1+t^{-2})$ on the positive half-line. Write $w=|RS|$. Its density on $(0,1)$ is at most $C\log(e/w)$ by §3 with $s=0$.

Since $|J-RS|\le 4d$, the difference $|Z-\log w|$ is bounded by $Cd/w$ for $w>10d$ and by $C+\log(10d/w)$ for $w\le10d$. Squaring and integrating against the density proves the claim: both contributions are $O(d\log(1/d))$. Consequently $F\to F_*$ and the term with $\chi'$ in §9 costs at most $C\sqrt{d/l}$. The other errors are smaller.

The derivatives of $Z$ in all four variables $u,v,a,b$ are $O(1/d)$ by the regularization and boundedness of the derivatives of $J$. Also $\|X+Y-Z\|_\infty\le Cl$. The factors arising from spatial differentiation of $\chi$ therefore cost at most a constant times $|\nabla X|+|\nabla Y|$. Their $L^4$ norms are $O(\eta^{-3/4})=O(d^{-15/16})$ by integrating $(|\cos u|+\eta)^{-4}$ and its $v$ counterpart. The change to $x,y$ uses fixed linear factors. This proves all of (7).

For the later pairing, a useful sign check is
$$
  D_H V=2\sin x\sin y,\qquad
  \langle F_*,D_H V\rangle=-\|V\|_2^2=-1 .
$$
Equivalently $F_*$ has Fourier series
$$
   \sum_{n\ge1}\frac{(-1)^{n+1}}n
     [\cos(n(x+y))-\cos(n(x-y))]
$$
in $L^2$, from the real parts of the power series for $\log(1+z)$ with radial regularization. In particular the high-mode vector $A^{-1}F_*$ is well defined.

\newpage

## 11. Growth on an actual Euler orbit

Set $d=D_\epsilon$ and $T=\tau d/\epsilon$ where $\tau>0$ is a sufficiently small **fixed** number. Put $U=A^{-1}F_*$, $m=\|U\|_2>0$. Choose a smooth real high-mode vector $r_*$ of $L^2$ norm 1, even under simultaneous inversion, as close as desired to $-U/m$ in $L^2$ by truncating the series in §10 and normalizing. Take
$$
                   \omega(0)=H+\epsilon r_* .
$$
This is one fixed direction, independent of $\epsilon$. By (1) we have $|a-1|+|b|\le C\tau d$ up to time $T$, so (7) applies. Evaluate $F(t)$ using these parameters, with $d$ fixed in time. Write $u_r=\nabla^\perp Gr$; elliptic regularity and the two-dimensional Sobolev embedding give $\|u_r\|_4\le C\epsilon$.

Because $PF=0$ identically and $Ar$ has no first modes,
$$
 \frac{d}{dt}\langle r,F\rangle
 =\langle r,\partial_t F\rangle+
   \langle Ar,DF-aV+u_r\cdot\nabla F\rangle .
$$
The derivative is bounded by $C(\epsilon\sqrt{d/l}+\epsilon^2/d)$, uniformly in the choice of smooth direction. This uses $\|\partial_t F\|_2\le C\epsilon/d$ from (1) and (7). Since $d^{3/2}/\sqrt l=O(\epsilon)$, integration gives
$$
  \sup_{0\le t\le T}
  |\langle r(t)/\epsilon-r_*,F_*\rangle|\le C\tau+o(1).
$$
Here replacing $F$ by $F_*$ uses only the endpoint errors and $\|r\|_2\le\sqrt2\,\epsilon$.

Conservation gives $\|r(t)/\epsilon\|_A=\|r_*\|_A$. On expanding the squared distance and using $AU=F_*$ we get
$$
   \|r(t)/\epsilon+U/m\|_A^2
    \le\|r_*+U/m\|_A^2+C\tau+o(1).
$$
The order of choices is to fix the approximation first, then $\tau$, then take $\epsilon$ small. No derivative norm of $r_*$ enters the error constant.

\newpage

## 12. Closing the lower bound

Since $\|V\|_2=1$ and $H\perp V$, $b=\langle\omega,V\rangle$. By (1),
$$
  b'/\epsilon
     =\langle A(r/\epsilon),D_H V\rangle+O(d+\epsilon).
$$
Indeed the change in the shell has size $O(d)$ and $\|u_r\|_2=O(\epsilon)$. The leading pairing at $-U/m$ is $1/m$ by §10 and its variation is at most $\|r/\epsilon+U/m\|_A\|D_H V\|_2$. Thus with the choices in §11, $b'\ge\epsilon/(2m)$ up to $T$. The cosine coefficients $a\pm b$ are positive, with zero sine coefficients, so no translation can reduce the imbalance. Therefore
$$
           d(\omega(T))\ge |b(T)|\ge \tau D_\epsilon/(2m).
$$
Here $d(\cdot)$ denotes orbital distance again. Together with (4) this proves
$$
   0<\liminf_{\epsilon\downarrow0}M(\epsilon)/D_\epsilon
    \le\limsup_{\epsilon\downarrow0}M(\epsilon)/D_\epsilon\le2^{1/3}.
$$
The exponent and logarithm thus occur on smooth Euler trajectories, with the minimum time scale up to constant factors. The fixed direction here is subject to the smaller upper bound (6).

**Why this leaves an issue.** Our construction keeps an order-one fraction of the available high-mode norm aligned with a fixed vector, to provide a persistent derivative of $b$. In contrast, saturation requires the initial high-mode budget to concentrate. A proof that the coefficient is strictly smaller must be uniform over arbitrarily long times and initial directions depending on $\epsilon$. A bound only over the interval in §11, even a sharp one, would not suffice. Conversely, to attain the coefficient one needs just a sequence of actual trajectories approaching it. The matched pairs in §5 were constructed from value laws and cannot be assumed to be points on one trajectory.

Sections 13–15 give an independent analysis of the other degenerate case in [1, §5.4], the shear. These sections are not needed for the coefficient question.

\newpage

## 13. Companion result: amplification near a shear

Use the translation orbit of $S=\cos x$ in place of that of $H$. The all-time orbital upper bound $C\epsilon^{4/5}$ is [1, Theorem 1.1]. For clarity, $\|r\|_2\le\sqrt2\,\epsilon$ as before. The shell can be aligned as $a\cos x+b\cos y$ with nonnegative amplitudes, taking the larger first. A compactness argument as in §2 gives $a\to1,b\to0$ (use both the norm and the maximum), and the original larger axis stays the same by continuity, assuming the initial point is near $S$. We have $a=1+O(\epsilon+b^2)$. If $b\gg\epsilon$, the shell exceeds $1+cb$ on a region of measure at least $c\sqrt b$, by taking $|x|\le c'\sqrt b$ and $\cos y\ge3/4$. But the norm of its excess over 1 is at most $(1+\sqrt2)\epsilon$ by conservation of the law and the high-mode bound. This proves the stated order, also covering $b=O(\epsilon)$.

We show there are smooth initial data of distance at most $\epsilon$ with orbital distance at least $c\epsilon^{4/5}$ at $T=c_0\epsilon^{-2/5}$. The adjoint of the linearized vorticity generator at $S$ is $A\sin x\,\partial_y$. Start a test at $\cos y$ and evolve under this adjoint; write it as $F(t)=\Re(e^{iy}f(t,x))$. Then
$$
   f'=iA_1 W f,\qquad W=\sin x,\qquad
   \widehat{A_1 g}(n)=\frac{n^2}{1+n^2}\widehat g(n),\qquad f(0)=1 .
$$
This bounded generator on every one-dimensional Sobolev space preserves smoothness. Work with normalized complex $L^2$ on the circle. On mean-zero functions put
$$
 B=A_1^{1/2}W A_1^{1/2},\qquad z=A_1^{1/2}W1,\qquad
 f=1+A_1^{1/2}g .
$$
Then $B$ is bounded self-adjoint, and $g'=iBg+iz$, $g(0)=0$. If $\nu$ is its spectral measure at $z$, the spectral theorem gives
$$
         \|g(t)\|_2^2=\int\frac{4\sin^2(t\lambda/2)}{\lambda^2}\,d\nu(\lambda),
$$
with value $t^2$ for the integrand at zero.

\newpage

## 14. Spectral weight near zero

For $0<\delta\le1/2$,
$$
 \int\frac{d\nu(\lambda)}{\lambda^2+\delta^2}
   =\sup_{v\ne0}\frac{|\langle z,v\rangle|^2}
                        {\|Bv\|_2^2+\delta^2\|v\|_2^2}
                      \asymp \delta^{-1}.                      \tag{8}
$$
The equality is Cauchy–Schwarz after applying $(B^2+\delta^2)^{1/2}$. Write $w=A_1^{1/2}v$ of mean zero and $m=\int Ww$ with normalized measure. The numerator is $|m|^2$ and the denominator is comparable to
$$
                   \|Ww-m\|_2^2+\delta^2\|w\|_2^2
$$
since $A_1$ is between $1/2$ and 1 off constants and vanishes on them. Pointwise minimization bounds this below by $|m|^2\int\delta^2/(W^2+\delta^2)=|m|^2\delta/\sqrt{1+\delta^2}$ (substitute the tangent). For the reverse inequality take the odd $w=W/(W^2+\delta^2)$. Then $m=1-\delta/\sqrt{1+\delta^2}$, and replacing $m$ by 1 in the denominator estimate only increases it, giving the same integral without $|m|^2$.

In particular $\nu([-r,r])\le Cr$ for every $r>0$, extending by finiteness. The part of (8) outside $[-K\delta,K\delta]$ is at most $C/(K\delta)$ by dyadic shells. Fixing a large $K$ therefore gives $\nu([-K\delta,K\delta])\ge c\delta$. The sine integral in §13 is consequently comparable to $t$ for large $t$: restrict to $|\lambda|\le1/t$ for the lower bound and use dyadic shells for the upper bound. We obtain
$$
 \|F(t)\|_2\asymp\sqrt t\quad(t\ge1),\qquad
 \|\nabla F(t)\|_2\le C(1+t)^{3/2},\quad
 \|\nabla F(t)\|_\infty\le C(1+t)^2.
$$
For the derivatives write $f'=iW f-i(1-\partial_x^2)^{-1}W f$. Differentiate once and twice, keeping $iW$ as the skew generator and integrating the other terms. This gives first and second $L^2$ derivative bounds $C(1+t)^{3/2}$ and $C(1+t)^{5/2}$ respectively. One-dimensional Sobolev interpolation applied to $f_x$ gives the last bound, also sufficient for the $y$ derivative.

\newpage

## 15. Controlling the nonlinear remainder for the shear

Take
$$
  \omega(0)=S+\epsilon F(T)/\|F(T)\|_2,\qquad
                        T=c_0\epsilon^{-2/5}.
$$
Let $\eta=\omega-S$, $r=(I-P)\omega$. For $0\le t\le T$,
$$
                       \|P\eta\|_2\le C\epsilon^{4/5}.
$$
Indeed the $y$ modes have this bound for all times by §13. The speed of either $x$ coefficient is bounded by $C\epsilon(\epsilon^{4/5}+\epsilon)$ by (1): the horizontal velocity comes only from the $y$ modes and $r$. Integration over $[0,T]$ proves the assertion, without changing the frame. Take $c_0\le1$ throughout.

Pair the exact perturbation with $F(T-t)$. The linear terms cancel, leaving
$$
 \frac{d}{dt}\langle\eta,F(T-t)\rangle
              =\langle Ar,\nabla^\perp G\eta\cdot\nabla F(T-t)\rangle .
$$
The velocity from $P\eta$ is bounded in sup norm by $C\epsilon^{4/5}$ and gives integrated error at most $C\epsilon^{9/5}T^{5/2}$ for $T\ge1$. The velocity from $r$ has $L^2$ norm $O(\epsilon)$ and gives error $C\epsilon^2T^3$. Relative to the starting value $\epsilon\|F(T)\|_2\gtrsim\epsilon\sqrt T$, these are at most $C c_0^2$ and $C c_0^{5/2}$ respectively. Choose $c_0>0$ sufficiently small, independently of $\epsilon$. Then
$$
                \langle\eta(T),\cos y\rangle\ge c\epsilon^{4/5}.
$$
All translates of $S$ are orthogonal to $\cos y$. This proves the desired orbital lower bound. The choice of perturbation is allowed to depend on $\epsilon$. Unlike in §11 there is no assertion about a fixed direction.

The shear calculation gives no order-one separation from a fixed phase. Individual stability of a shear and the best orbital amplification coefficient for a cell are separate problems.

\newpage

## 16. Which travelling waves could test the shear?

Here is a related exclusion in the notation of §13. Although [1] uses translation in $y$, one might try a velocity with **both** components. We show that for a smooth exact wave $\omega(t)=\Omega(x-ct,y-et)$ sufficiently close initially in $L^2$ to $S$, one necessarily has $c=0$. There is no restriction on $e$. This does not exclude more general time-dependent motion.

Suppose instead a sequence has $\|\Omega-S\|_2\to0$ and $c\ne0$. Equation (1) applied at time zero to the first $x$ modes gives $c=o(1)$, since the amplitude tends to 1. Write $\psi=G\Omega$. Then $\psi-\cos x\to0$ uniformly and in $H^2$, by elliptic regularity and embedding. In the moving frame $\Omega$ is constant on connected regular level curves of $\psi+ex-cy$.

Take $I=[\pi/4,3\pi/4]$ if $e\le0$ and $I=[-3\pi/4,-\pi/4]$ otherwise. Set
$$
 P(x)=\frac{\cos x+ex}{1+|e|},\quad
 g(x,y)=\frac{\psi(x,y)+ex}{1+|e|},\quad
 \sigma=\frac{c}{1+|e|}.
$$
Here $1/\sqrt2\le|P'|\le1$ with constant sign. Also $\|g-P\|_\infty=o(1)$. Choose a cut $y_0$ on which the $L^2(I)$ errors of $g_x$ from $P'$ and $\Omega$ from $\cos x$ tend to zero by averaging. Choose an integer $k$ of either sign such that $\Delta=2\pi k\sigma\in[1/8,1/6]$; this is possible for small nonzero $\sigma$.

Most values $z$ in $P(I)$ at distance at least $1/8$ from its ends have exactly one preimage in $I$ under $g(\cdot,y_0)$. Indeed they have at least one and
$$
      \int_{\mathbb R}\#\{x\in I:g(x,y_0)=z\}\,dz
          =\int_I |g_x(x,y_0)|\,dx=|P(I)|+o(1).
$$
For this conclusion use the coverage of the **whole** interval except $o(1)$ near the ends. The measure of the image of the cut points with $|\Omega-\cos x|$ larger than $1/100$ is also $o(1)$, by Cauchy–Schwarz and the derivative bound.

\newpage

## 17. Two cuts and a finite trajectory test

Choose $z$ at least $1/3$ from the endpoints of $P(I)$ so that both $z$ and $z+\Delta$ have unique good preimages as above. This leaves positive measure since $|P(I)|\ge\pi/(2\sqrt2)$. By Sard's theorem also choose $z$ regular for $g(x,y)-\sigma(y-y_0)$ in the rectangle between $y_0$ and $y_0+2\pi k$, and for its two horizontal restrictions. The level $z$ cannot meet the vertical sides by uniform closeness to $P$ and the bound on $\Delta$. By periodicity its only boundary points are the two selected preimages, one on each cut. A compact regular one-manifold with just these two boundary points joins them by an arc. The values of $\Omega$ there must agree. But the two $x$ coordinates differ by at least $\Delta-o(1)$, so the cosine values differ by at least $(\Delta-o(1))/\sqrt2$. This contradicts the two errors of at most $1/100$.

**A finite check for the cell problem.** [segment.py](segment.py) checks an approximate vorticity $w(s)$, $s=t/T\in[0,1]$, polynomial in $s$ and a finite Fourier sum in space with real inversion-symmetric coefficients. Compute the full residual
$$
       R=w_s+T\nabla^\perp Gw\cdot\nabla w=\sum_j R_js^j
$$
including every generated mode. For the exact solution starting at $w(0)$, subtract the equations and advect the error by the exact velocity. The remaining velocity difference has $L^2$ norm no greater than the vorticity error by the Fourier multiplier. Hence the endpoint error in $L^2$ is bounded by
$$
     e^B\sum_j\frac{\|R_j\|_2}{j+1},\quad
     B=T\sum_{j,k}|k|_1|\widehat w_j(k)| .
$$
Use $(1-B/N)^{-N}$ with integer $N>B$ and rational square-root brackets. The orbital distance is 1-Lipschitz and for real $w$ its square is
$$
 \|w\|_2^2+1-2|\widehat w(1,0)|-2|\widehat w(0,1)|.
$$
For [example.json](example.json), distance grows from $1/32$ to at least $0.03155113$ by $T=1/3$. This is a local illustration, not an asymptotic certificate.

\newpage

## 18. Evidence and relation to prior work

![The imbalance changes the two saddle values in opposite directions. The right panel shows the left side of (2) and its limit.](saddles.png)

1. F. Wang, X. Zhu and B. Zuo, [Stability and instability of first Laplacian eigenstates for the Euler equation on a square 2-torus](https://arxiv.org/abs/2612.33924v1), 21 December 2026. See Theorems 1.1, 1.2, 1.4, Remarks 1.3, 1.5, and §5.4. Our §§3–4 use their saddle splitting and distribution approach, including the arcsine representation. They obtain the orders for the static comparison; the coefficient, moving test and trajectory estimates here are for review.
2. T. M. Elgindi, [Remark on the stability of energy maximizers for the 2D Euler equation on the two-torus](https://arxiv.org/abs/2307.12290v2), [journal article](https://doi.org/10.3934/cpaa.2024019), 2024, §1.2 and Theorem 1.3. Stability up to translations; sharpness and the individual problem.
3. F. Wang, G. Wang and X. Zhu, [Quantitative stability of first Laplacian eigenstates for the incompressible Euler equation on a flat 2-torus](https://arxiv.org/abs/2606.12973v1), 2026, §5.
4. T. M. Elgindi, [Dynamics of ideal fluid flows](https://arxiv.org/abs/2511.16254v2), §4.3, for the distinction concerning Lyapunov stability. See also the [fixed-phase question PC-13660](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13660).

[Research record](log.md) and [reproduction guide](README.md). Prepared using OpenAI Codex (gpt-6.3-astra xhigh) for source search, analysis, software and writing. Original text and data CC BY 4.0; code Apache-2.0.

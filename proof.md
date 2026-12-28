# The last growing ripple on a freely pulsating bubble

**Xinglang Zhang**, Independent Researcher  
**Zhiqing Cui**, HKUST

Equal contributions. Research note for review, 28 December 2026.

## Abstract

Surface tension suppresses the instantaneous Rayleigh–Taylor mechanism above a particular angular degree. How far beyond it do **periodic** instabilities reach? We take a conservative Rayleigh–Plesset orbit and follow all inviscid shape equations for one full radial period. If $E$ is the nondimensional energy, the instantaneous threshold is $\sqrt2 E+O(1)$.

We derive a deterministic limiting density of growing modes on the $\sqrt E$ scale. Even a logarithmically receding band contains growing modes for **every** sufficiently large energy. In the other direction an analytic approximation, iterated to exponentially small error, bounds the measure of resonances over the entire remaining infinite tail.

For uniform energy on $[X,2X]$, with probability tending to one, the excess of the highest unstable degree over $\sqrt2 E$ is between positive constant multiples of $\sqrt E\log E$. We ask whether a specific coefficient is correct. Our bounds do not give it.

## Reading guide

The next page shows a finite example and the limiting density. Sections 1–2 specify the question and results; Sections 3–6 prove the lower bound, Sections 7–9 the upper. Section 10 explains the independently checkable examples. The analysis is for a lossless linear model, not a breakup criterion for real compressible liquids.

\newpage

# Two views of the edge

\begin{center}
\includegraphics[width=.98\linewidth]{edge.pdf}
\end{center}

**A.** Above the dashed line the Floquet multiplier has modulus greater than one. The seven values are rounded from certified intervals. Stopping at the first stable degree misses later instabilities.

**B.** Theorem 1 gives the density under integration over any fixed interval in $s$. At the center it equals one half. No pointwise convergence of an individual mode is implied.

\newpage

# 1. Model and question

Use density and surface tension one, constant external pressure three and gas pressure $2R^{-5}$ (polytropic exponent $5/3$). For radius $R>0$ take the free oscillation
$$
 R\ddot R+\tfrac32\dot R^2=2R^{-5}-3-2/R,
 \qquad
 E=\tfrac12 R^3\dot R^2+U(R),\quad U(R)=R^{-2}+R^2+R^3.
$$
Multiplication by $R^2\dot R$ gives conservation. Strict convexity, divergence at both ends and $U(1)=3$ give two simple turning points $a<1<b$ at every $E>3$. The period is finite by square-root integrability there.

For the absolute amplitude $f$ of a spherical harmonic of integer degree $n\ge2$ take the inviscid equation [1,2]:
$$
 \ddot f+3\frac{\dot R}R\dot f+
 \left(\frac{\beta}{R^3}-(n-1)\frac{\ddot R}{R}\right)f=0,
 \qquad \beta=(n-1)(n+1)(n+2).
 \tag{1}
$$
Let $D_n(E)$ be half the trace of the transfer for $(f,\dot f)$ over a radial period. The determinant is one by integration of the first derivative coefficient. Thus exponential growth for some initial data means $|D_n|>1$; equality does not count. Count each degree just once. Put
$$
 L(E)=\sup\big(\{0\}\cup\{n\ge2: |D_n(E)|>1\}\big),
 \qquad A=7\sqrt2/2,\qquad c=\pi/\sqrt A.
$$
Infinity is allowed. Continuity in $E$ for each degree ensures measurability.

**Question.** For $E$ uniform on $[X,2X]$, does
$$
 \frac{L(E)-\sqrt2 E}{\sqrt E\log E}
 \ \xrightarrow[X\to\infty]{\rm probability}\ \frac1{2c}\ ?
 \tag{2}
$$
All logarithms are natural. Only $E$ is sampled; there is no phase randomization.

\newpage

# 2. Results and the gap

Write $s_n=(n-\sqrt2 E)/\sqrt E$.

**Theorem 1 (local count).** For every fixed real interval $I$ of positive finite length,
$$
 \lim_{E\to\infty}\frac1{\sqrt E}
 \#\{n:s_n\in I,\ |D_n(E)|>1\}
 =\int_I \frac2\pi\arctan(e^{-cs})\,ds .
 \tag{3}
$$

**Theorem 2 (extent).** For every $0<q<1/(12c)$ and all sufficiently large $E$ there is a growing degree with
$$
 q\log E\le s_n\le q\log E+1.
$$
For some finite $C$, the probability that any growing degree has $s_n\ge C\log E$ tends to zero for the sampling in (2). In particular $L(E)$ is finite almost everywhere at sufficiently high energies (also shown directly in Section 9).

## Why the particular question?

The density in (3) has a right tail asymptotic to $(2/\pi)e^{-cs}$. Extrapolating it would suggest about
$$
 \frac{2\sqrt E}{\pi c}\exp(-cu)
$$
growing degrees beyond offset $u$. This changes from large to small around $u=(\log E)/(2c)$. This is **only a prediction**: (3) does not control moving, increasingly rare targets. Even a sharp mean count would not by itself exclude clustering.

At that scale one needs resolution of order $E^{-1/2}$ in phase or $E^{-1}$ in the half-trace. The matching error below is larger. The exponential estimate in the tail loses the sharp exponent. A proof must also address the joint behavior of many degrees along a single family of orbits.

\newpage

# 3. Exact variables

The sign test in (1) compares $(n+1)(n+2)$ with
$$
 R^2\ddot R=5R^{-4}-3ER^{-2}+R.
$$
This is convex as a function of $R^{-2}$. Its maximum is at the inner turn, since acceleration is negative at the outer one. There it is $2a^{-4}-3a^2-2a=2E^2+O(1)$, using $a=E^{-1/2}(1+O(E^{-2}))$. Hence the sign test alone has the threshold stated in the abstract.

Set
$$
 r=\sqrt E R,\quad x=\log r,\qquad
 d\tau=\sqrt{2E}\,R^{-5/2}\,dt,\qquad y=e^{x/4}f.
$$
Use primes for $\tau$ derivatives, the inner turn at zero and the outer turn at $T$. Direct substitution gives
$$
 \begin{aligned}
 (x')^2&=1-r^{-2}-r^2/E^2-r^3/E^{5/2}=:F(r),\\
 x''&=r^{-2}-r^2/E^2-\tfrac32 r^3/E^{5/2},\\
 y''+Qy&=0,\qquad
 Q=\frac{\beta r^2}{2E^2}+j(x')^2-kx'',\\
 j&=(24n-25)/16,\qquad k=n-3/4 .
 \end{aligned}\tag{4}
$$
In fact the first derivative in the equation for $f$ is $x'f'/2$ and the acceleration term is $-(n-1)(x''-3(x')^2/2)f$. The periodic, invertible change of state preserves the trace. Expanding,
$$
 Q=j-\frac{j+k}{r^2}
 +\left(\frac{\beta}{2}-j+k\right)\frac{r^2}{E^2}
 +\frac{7r^3}{16 E^{5/2}}.
 \tag{5}
$$
In particular $Q$ increases strictly from minimum to maximum radius. The time and dependent-variable changes matter: the sign of $Q$ itself is not our definition of growth.

\newpage

## Radial estimates used below

Let $B=E^{5/6}$. The two roots of $F$ are $r_-=1+O(E^{-2})$ and $r_+=B(1+O(E^{-1/3}))$; substitute $r=Bv$ for the latter. On $[2,B/2]$, $F$ is bounded below. The two remaining pieces have bounded $\tau$ lengths by the simple limiting roots in $r$ and $v$ respectively. In particular
$$
 T=O(\log E),\qquad \int_0^T r\,d\tau\asymp B.
 \tag{6}
$$
Near zero,
$$
 x=O(E^{-2})+(1+O(E^{-2}))\tau^2/2+O(\tau^4).
$$
This follows from (4), evenness, and bounded derivatives on a fixed neighborhood. Thus $r$ grows away from 1 on any fixed short initial segment.

## Transfer convention

For any smooth positive frequency $w$, write the state as
$$
 Z_w=\left(\sqrt w\,y,\ \frac{y'+w'y/(2w)}{\sqrt w}\right)^t .
$$
With phase time $\int w$, the first component has derivative the second and satisfies the oscillator equation with coefficient $1+\mathcal R/w^2$, where
$$
 \mathcal R= Q-w^2+\mathcal D(w),\qquad
 \mathcal D(w)=-w''/(2w)+3(w'/w)^2/4.
 \tag{7}
$$
Variation of constants around the orthogonal transfer
$$
 P(\theta)=
 \begin{pmatrix}\cos\theta&\sin\theta\\-\sin\theta&\cos\theta\end{pmatrix}
$$
bounds the error from $P(\int w)$ by $\exp(\int|\mathcal R|/w)-1$, integrals in $\tau$. This works across the outer turn since the time variable is regular there.

\newpage

# 4. Matching through the bounce

Fix $S>0$. Throughout Sections 4–6 let $s=s_n\in[-S,S\log E]$ and allow real $n$ for interpolation. Set
$$
 d=(AE)^{1/4},\quad z=d\tau,\quad
 K=M E^{1/12},\quad \tau_0=K/d,\quad \lambda=2s/\sqrt A .
$$
Here $M$ is a sufficiently large **fixed** constant, specified by the curvature comparison in Section 6. Expanding (5) on $|z|\le K$ yields
$$
 \frac{Q}{d^2}=z^2+\lambda+\eta,\qquad
 |\eta|\le C_S E^{-1/2}(1+s^2+z^4).
 \tag{8}
$$
Indeed the terms of order $E$ come from $n^3r^2/(2E^2)+n(3/2-5/(2r^2))$. At $r=1,n=\sqrt2 E$ they cancel, with $n$ derivative 2 and $x$ derivative $7\sqrt2 E$. Mixed terms are bounded using $2|s|z^2\le s^2+z^4$.

## A uniform perturbation estimate

For the comparison equation $Y_{zz}+(z^2+\lambda)Y=0$, the transfer between any two points is bounded in states
$$
 (m^{1/2}Y,m^{-1/2}Y_z)^t,\qquad
 m=(1+z^2+|\lambda|)^{1/2},
$$
with a constant depending only on the lower bound for $\lambda$. For $\lambda\ge1$ use (7) with $w=\sqrt{z^2+\lambda}$: the total error integral is $O(\int (z^2+\lambda)^{-3/2}dz)=O(1/\lambda)$. The two normalizations are uniformly equivalent since $|w'|/w^2$ is bounded.

For bounded $\lambda$ use the same argument outside a fixed compact interval containing the possible turning points and ordinary bounded-coefficient propagation inside.

\newpage

Variation of constants in these states therefore changes the transfer over $[-K,K]$ by
$$
 O_S\left(\int_{-K}^K |\eta|/m\,dz\right)
 =O_{S,M}(E^{-1/6}),
$$
since $E^{-1/2}((1+s^2)\log(2K)+K^4)=O_{S,M}(E^{-1/6})$. The exponential factor from Gronwall is bounded.

## Connection across the comparison equation

Set $X_0=\sqrt2 K$, $p=-\lambda/2$,
$$
 \begin{aligned}
 h&=\sqrt{1+e^{2\pi p}}-e^{\pi p},\qquad H=\mathrm{diag}(\sqrt h,1/\sqrt h),\\
 \omega&=X_0^2/4-p\log X_0+\pi/4+\tfrac12\arg\Gamma(1/2+ip).
 \end{aligned}
$$
Take the continuous argument from $p=0$. With $X=\sqrt2 z$ the comparison equation has coefficient $X^2/4-p$. In order, use columns $W(p,X),W(p,-X)$ from [3]. At the positive end, in the $Z_w$ convention for $z$ with $w=\sqrt{z^2+\lambda}$, their matrix is, up to a common constant,
$$
 P(\omega) H + O_{S}\big((1+|\lambda|)^2/K^2\big).
 \tag{9}
$$
At the negative end it is the same matrix with columns interchanged and the second row negated.

Here is justification for uniformity. For each fixed real $p$, [3] gives the large positive $X$ cosine and sine with prefactors $\sqrt{2h/X}$ and $\sqrt{2/(hX)}$. The common constant after normalization in $z$ is $2^{1/4}$. The limiting coefficients in the rotating basis exist, including the derivative row, by the integrable error in (7). The first-row asymptotic identifies both constants by sequences at phases 0 and $\pi/2$ modulo $2\pi$.

\newpage

Now propagate back from infinity to $K$. For all parameters in our range the integral of $|\mathcal D(w)|/w$ there is $O(K^{-2})$. The error of replacing the phase derivative by $z+\lambda/(2z)$ integrates to $O(\lambda^2/K^2)$. Since $h$ and $1/h$ are bounded for $\lambda$ bounded below, these estimates prove (9) without assuming a fixed-parameter remainder uniform on a growing set.

## Joining to physical time

Use $w=\sqrt Q$ at the two cuts in $\tau$. Relative to the $z$ comparison states remove the same scalar $\sqrt d$ at both ends. The frequency ratio differs from one by $O_S(E^{-1/2}(1+s^2+K^4)/K^2)$. Each shear from the derivative term in $Z_w$ is $O_S(K^{-2})$ there: in physical scaled time $|Q'|=O(E|\tau_0|)$ and $Q\asymp E\tau_0^2$. Thus the full inner transfer in the cut states is
$$
 P(\omega)\begin{pmatrix}0&-h\\1/h&0\end{pmatrix}
 P(\omega)+O_{S,M}(E^{-1/6}\log^2 E).
 \tag{10}
$$
To check the signs, let $J=\mathrm{diag}(1,-1)$ and let $V$ interchange coordinates. Positive and negative leading column matrices are $P(\omega)H$ and $JP(\omega)HV$. Multiply the first by the inverse of the second. This gives (10); a wrong reflection at one end would interchange peaks and zeros or even give a wrong determinant.

Both the comparison and the exact inner matrix are bounded in this range. This is why the calculation can track the weakly reflecting side of the transition with absolute errors.

\newpage

# 5. Outer phase

Start at $\tau_0$ and end at $2T-\tau_0$. On the initial part up to any sufficiently small fixed $t_*>0$,
$$
 Q\asymp E\tau^2,\quad |Q'|\lesssim E\tau,\quad |Q''|\lesssim E.
$$
Indeed the $O_S(\sqrt E\log E)$ possible mismatch at zero is $o(E\tau_0^2)$, and $Q$ rises quadratically by (4)–(5). From $t_*$ to $T$, $Q\asymp Er^2$ and the first two derivatives are $O(Er^2)$: $x',x''$ are bounded and the leading coefficient of $r^2$ is positive of order $E$. On any fixed range away from $r=1$ the limiting $Q/E$ is strictly positive. Reflection covers the return journey.

Apply (7) with $w=\sqrt Q$. The integrated error is at most
$$
 O\left(E^{-1/2}\int_{\tau_0}^{t_*}\tau^{-3}\,d\tau+
 E^{-1/2}\log E\right)=O_M(E^{-1/6}).
$$
Returning in the periodic cut states, take the half-trace of the product with (10). This gives
$$
 \begin{aligned}
 D_n(E)&=\sqrt{1+e^{-2cs}}\ \sin\Phi(n,E)
   +O_{S,M}(E^{-1/6}\log^2 E),\\
 \Phi(n,E)&=2\int_{\tau_0}^T\sqrt{Q}\,d\tau+2\omega.
 \end{aligned} \tag{11}
$$
Here $(h+1/h)/2=\sqrt{1+e^{2\pi p}}$ and $\pi p=-cs$. In particular the large positive $s$ dependence is quadratic in the reflection amplitude at a trace maximum.

\newpage

# 6. Sampling integer degrees

We need curvature of the **phase**, not just its magnitude. We prove
$$
 \partial_n^2\Phi\asymp E^{-2/3},\qquad \partial_n^2\Phi>0.
 \tag{12}
$$
All differentiation holds $E$ and the cuts fixed. Compare $\sqrt Q$ with $w_0=r\sqrt{\beta/2}/E$. The integral of $\partial_n^2 w_0$ from $\tau_0$ to $T$ is positive and comparable to $E^{-3/2}B=E^{-2/3}$ by (6) and $(\sqrt{\beta})''\sim3/(4\sqrt n)$, here differentiated in $n$. The leading lower bound can be taken independently of fixed $M$ by just integrating over $r\in[B/4,B/2]$.

On the short initial piece, $|Q_n|=O(1)$, $|Q_{nn}|=O(E^{-1})$, so the integral of $|\partial_n^2\sqrt Q|$ there is
$$
 O\left(E^{-3/2}\int_{\tau_0}^{t_*}(\tau^{-1}+\tau^{-3})\,d\tau\right)
 \le C_0 M^{-2} E^{-2/3}+O(E^{-3/2}\log E).
$$
Here $C_0$ is independent of fixed $M\ge1$ for sufficiently large $E$; the analogous $w_0$ integral is $O(E^{-3/2})$.

On the remaining piece $Q-w_0^2$ is affine in $n$ and has size $O(E)$ with derivative $O(1)$, by (4). Since both frequencies are comparable to $\sqrt E r$, differentiating their difference as $(Q-w_0^2)/(\sqrt Q+w_0)$ twice gives $O(E^{-3/2}/r)$. The integral is $O(E^{-3/2}\log E)$.

Finally $\partial_n^2\omega=O(E^{-1})$: the second derivative of the gamma term in $p$ is bounded by the absolutely majorized trigamma series at real part $1/2$. Choose $M$ large enough that the $M^{-2}$ term cannot cancel even half the main lower bound. This proves (12).

\newpage

## Phase discrepancy

On any interval in $s$ of fixed positive length within the range of (11), there are $N\asymp\sqrt E$ degrees. Uniformly in the placement of that interval, the phases modulo $\pi$ have interval discrepancy $O(E^{-1/10})$. Here and below constants may depend on its length.

Indeed the second derivative bound for exponential sums gives for $1\le m\le H_0=\lfloor E^{1/2}\rfloor$
$$
 \frac1N\left|\sum \exp(2im\Phi(n,E))\right|
 \lesssim m^{1/2}E^{-1/3}+m^{-1/2}E^{-1/6}.
$$
One can see this directly: the derivative of $m\Phi/\pi$ increases at a rate comparable to $\mu=m E^{-2/3}$. Discard where it is within $\sqrt\mu$ of an integer, losing $O((1+N\mu)(1+\mu^{-1/2}))$ points including adjacent endpoints. On each intervening interval the first differences are monotone between those integer margins. Summing by parts with the reciprocal of $e^{2\pi i\Delta}-1$ for first difference $\Delta$ costs $O(\mu^{-1/2})$ per interval, since the imaginary part is a constant multiple of a monotone cotangent and the real part constant. There are $O(1+N\mu)$ intervals.

For completeness, enlarge or shrink a test arc by $\delta=E^{-1/10}$ at each end and convolve with the uniform probability on $[-\delta,\delta]$ on the phase circle. These majorize and minorize the indicator, using constants if necessary. The means differ from the target by $O(\delta)$ and Fourier coefficients are $O(\min(1/m,1/(\delta m^2)))$ by integrating exponentials. Summing absolutely above $H_0$ and using the preceding estimate below it gives discrepancy
$$
 O(\delta+1/(\delta H_0)+E^{-1/3}/\sqrt\delta+E^{-1/6})=O(E^{-1/10}).
$$

## Deducing the counts

With $s$ frozen, the fraction of a phase period satisfying
$$
 \sqrt{1+e^{-2cs}}\,|\sin\Phi|>1
$$
is $(2/\pi)\arctan(e^{-cs})$. Partition a fixed $I$ into small fixed intervals, use maximum and minimum prefactors and include the uniform error of (11) on either side of the threshold. The limiting phase has no atoms, including at equality. First let $E$ tend to infinity, then shrink the mesh. This proves (3).

\newpage

## A lower bound beyond fixed bands

On $q\log E\le s\le q\log E+1$ put $b_0=e^{-c}E^{-cq}$. The prefactor in (11) is at least $\sqrt{1+b_0^2}$. Take the arc of radius $b_0/2$ around $\pi/2$ modulo $\pi$. Throughout that arc,
$$
 \sqrt{1+b_0^2}\,|\sin\Phi|\ge1+b_0^2/4
$$
for all sufficiently large $E$. If $cq<1/12$, the error in (11) is $o(b_0^2)$, and the discrepancy is $o(b_0)$. Thus the arc has growing degrees; in fact their number in this band is at least a constant times $\sqrt E\, b_0$. This proves the first half of Theorem 2.

## Why another argument is needed

Even a very accurate approximation to the half-trace can miss tiny resonant intervals near $+1$ and $-1$. The remaining argument controls the measure of all such intervals together. It uses positivity and analyticity above the instantaneous threshold and differentiates at **fixed integer degree**, rather than interpolating at fixed energy as in Section 6.

In the next sections constants are absolute once fixed neighborhoods are chosen. We give details of the error exponent because a fixed algebraic approximation on the scale $s\asymp\log E$ would not justify the upper bound after summation over infinitely many degrees.

\newpage

# 7. The positive tail

Fix $n$ and work where
$$
 n\ge\sqrt2 E+\sqrt E\log E,\quad
 H=n^{3/2}/E,\qquad \delta=\min(1,n/E-\sqrt2).
$$
Here $H$ is a scalar unrelated to the diagonal matrix of Section 4. Use two local time coordinates: forward $\tau$ from the minimum up to $r=2$, and backward $u=T-\tau$ from the maximum up to that same section. Denote their lengths by $t_i,t_o$. In particular $T=t_i+t_o$. These are regular coordinates even at the turns.

## Inner coordinate

For $0\le\tau\le t_i$,
$$
 Q\asymp H^2(\delta+\tau^2),\qquad t_i\asymp1 .
 \tag{13}
$$
To see this, divide (5) by $H^2$. At $r_-$ the value is $1/2-(E/n)^2+O(1/E)$, comparable to $\delta$, and on $[r_-,2]$ the derivative in $r$ is bounded above and below by positive constants. Also $r-r_-\asymp\tau^2$ by (4) on this segment.

Write $\zeta=\log E$ and use a subscript 0 for a real center. With $l=(\delta+\tau_0^2)^{1/2}$, $Q$ extends analytically to
$$
 |\tau-\tau_0|<\epsilon l,\qquad
 |\zeta-\zeta_0|<\epsilon\delta,
 \tag{14}
$$
remaining within half its positive central value for sufficiently small absolute $\epsilon$. Indeed $x$ solves (4) with analytic initial data from the simple root and zero velocity. On this bounded piece the solution has uniform complex neighborhoods: the limiting trajectory is $r=\cosh\tau$, and analytic ODE continuation over a compact interval applies with small parameters $E^{-2},E^{-5/2}$. The section length is likewise analytic by transversality. In particular $|\partial_\zeta t_i|=O(1)$.

\newpage

The normalized coefficient $Q/H^2$ and its derivatives are uniformly bounded on smaller fixed neighborhoods, since $E/n$ is bounded. Its $\tau$ derivative vanishes at zero by evenness. Its variation on (14) is therefore $O(\epsilon l^2)$, and $H^2$ itself changes by at most a relative $O(\epsilon\delta)$. This proves the disk assertion.

## Outer coordinate

Use $v=r/B$, $\alpha=E^{-1/3}$ and $\gamma=E^{-5/3}$. Then
$$
 G(v)=1-v^3-\alpha v^2-\gamma/v^2,\qquad
 v_u=-v\sqrt{G(v)},\qquad v(0)=v_+=r_+/B.
$$
For real centers $0\le u_0\le t_o$, one has
$$
 Q\asymp H^2r^2.
 \tag{15}
$$
For example, the capillary term in (4) is comparable to $H^2r^2$ and the only possible negative contribution there, $-k x''$, is bounded below by $-n/r^2$. For $r\ge2$ this cannot cancel the capillary term.

We claim that $Q$ stays within half its central value on **fixed** complex disks of small absolute radii in $u$ and $\zeta$, independent of $t_o$. Near the turn down to $v=1/2$, the same compact-interval argument works in $\log v$, using the second derivative equation in (4) and the simple root at $v_+$. Write $u_*$ for the time of hitting $1/2$.

Beyond this section use the time map in $w=\log v$:
$$
 u=u_*+\int_w^{-\log 2}
 [1-e^{3y}-\alpha e^{2y}-\gamma e^{-2y}]^{-1/2}\,dy.
 \tag{16}
$$
On the real path the sum subtracted is at most $1/8+\alpha/4+1/4$. The integrand extends boundedly to fixed thin complex neighborhoods of the path and parameter.

\newpage

Its $\zeta$ derivative at fixed $y$ is bounded by a constant times $|\alpha e^{2y}|+|\gamma e^{-2y}|$, with integral bounded independently of the length. All local $w$ derivatives of fixed order of the time map are bounded, and its first $w$ derivative has modulus bounded below. The change at fixed real $w$ under a small change of $\zeta$ is uniformly small by the integral estimate. Thus local inversion gives analytic $w$ on disks of uniform radii about every real $(u_0,\zeta_0)$, with bounded variation there. More explicitly, on a small fixed circle in $w$ the linear term dominates the quadratic remainder uniformly; shrink the two input disks so the perturbation is smaller than the resulting boundary margin.

Consequently $r=B e^w$ has uniformly small relative variation on sufficiently small disks. Substitution into (5), using (15) and bounds for each term, proves the claim. Also
$$
 t_o=O(\log E),\qquad |\partial_\zeta t_o|=O(1),
 \tag{17}
$$
by (16) with $w=\log(2/B)$ and the same integral estimate. These facts avoid differentiating the singular quadrature at either radial turn.

## Radial integral and derivative

We will need
$$
 J_o=\int_0^{t_o}r\,du=B(I+o(1)),\qquad
 \partial_\zeta J_o=B(5I/6+o(1)),\qquad
 I=\int_0^1\frac{dv}{\sqrt{1-v^3}} .
 \tag{18}
$$
Divide $J_o$ by $B$. The resulting integral is $\int_{2/B}^{v_+}dv/\sqrt{G(v)}$. Above $1/2$, the substitution $v=v_+-z^2$ removes the endpoint singularity with analytic parameter dependence at $(\alpha,\gamma)=(0,0)$. Below $1/2$, dominated convergence applies, and differentiating contributes $O(\alpha+\gamma B+1/B)$ including the lower endpoint. Thus the quotient tends to $I$ with $\zeta$ derivative tending to zero.

\newpage

# 8. Iterating the frequency correction

For an integer $N\ge1$ with $N\le\kappa H\delta$ for a sufficiently small absolute $\kappa$, set
$$
 w_0=\sqrt Q,\qquad w_{j+1}=\sqrt{Q+\mathcal D(w_j)}
 \quad(0\le j<N).
 \tag{19}
$$
Here $w_0$ denotes the **full** frequency, not the capillary comparison used in Section 6. We use positive roots on the real cycle. The operations are local, even under time reversal, and preserve periodicity. In particular the definitions from the two time directions agree.

## Disk estimates

At an inner real center put $l=(\delta+\tau_0^2)^{1/2}$, $P_*=Hl$; at an outer center put $l=1$, $P_*=Hr(u_0)$. Thus $P_*l\ge H\delta$. On the disks from Section 7 the magnitude of $Q$ is comparable to $P_*^2$ and its real part is positive. Use the same parameter disk throughout and nested time disks of radii
$$
 \epsilon l(1-j/(2(N+1))),\quad j=0,\ldots,N+1.
$$

On the $j$th disk take functions $f,g$ within a small fixed multiple of $P_*$ of $w_0$ in sup norm. Cauchy estimates to the next disk and (7) imply
$$
 \begin{aligned}
 \|\mathcal D(f)\|&\le C(N/l)^2,\\
 \|\mathcal D(f)-\mathcal D(g)\|
 &\le C(N/l)^2\|f-g\|/P_* .
 \end{aligned}
$$
Indeed the functions have moduli bounded below by a multiple of $P_*$; bound the differentiated numerators by Cauchy and subtract the reciprocals over a common denominator. The square root after adding $Q$ has Lipschitz factor $C/P_*$ there, since $N/(lP_*)\le\kappa$.

\newpage

Choose $\kappa$ so the iteration stays inside the specified ball around $w_0$ and its Lipschitz factor between successive disks is at most $1/2$. For the first difference apply Cauchy directly over the available gap, then sum the geometric series. We obtain, with $\mathcal R_N$ from (7),
$$
 |w_N-w_0|\le C P_* (N/(lP_*))^2,\qquad
 |\mathcal R_N|\le C P_*^2\,2^{-N}.
 \tag{20}
$$
The residual is $\mathcal D(w_N)-\mathcal D(w_{N-1})$; the final disk was reserved for these derivatives. The first bound holds throughout the parameter disk at the time center, so its $\zeta$ derivative costs at most an extra $C/\delta$ inside and $C$ outside, by Cauchy. These estimates use **fixed** iteration count when differentiating.

## Trace error

The full integrated residual divided by $w_N$ is $O(HB\,2^{-N})$ by (6), (13) and (15). Whenever this is small, periodicity of $Z_{w_N}$ and (7) imply
$$
 |D_n(E)-\cos\Theta_N|\le C HB\,2^{-N},\qquad
 \Theta_N=2\int_0^T w_N\,d\tau .
 \tag{21}
$$
Only the exponential decay with $N$ matters here. We do not use $2^{-N}$ to infer a sharp reflection constant.

\newpage

# 9. From phase to energy measure

First we prove the phase sweeps monotonically. Uniformly in the tail and for admissible fixed $N$,
$$
 \partial_\zeta\Theta_N
 =-\tfrac13\,\frac{\sqrt{\beta/2}}{E}\,B(I+o(1)).
 \tag{22}
$$
Indeed on the inner segment, the integral and its derivative are bounded by $O(H/\delta)$ including the endpoint, by (13), (14), (20) and Cauchy. This is $o(HB)$ since $\delta\ge E^{-1/2}\log E$.

On the outer segment (20) bounds the difference $w_N-\sqrt Q$ and its $\zeta$ derivative by $C N^2/(Hr)=O(H/r)$. Also
$$
 \sqrt Q-\frac{\sqrt{\beta/2}}E r=O(H/r)
$$
with the same derivative bound. For the latter, use (4) on the fixed disks: the difference of squares is $O(n)$ and the sum has modulus at least a constant times $Hr$, taking smaller disks if needed. Since $n=O(H^2)$, Cauchy gives the bound.

Integrating these errors and including the moving end costs $O(H\log E)=o(HB)$ by (17). The main term is $2\sqrt{\beta/2}J_o/E$ whose derivative gives (22) by (18). In particular
$$
 -\partial_E\Theta_N\asymp n^{3/2}E^{-7/6}.
$$
The minus sign uses fixed $n$; differentiating along a moving angular degree would not justify an energy-measure bound.

\newpage

## Summing every higher degree

Take $X$ large and $C_1\ge 1$. For each $n$ restrict $[X,2X]$ by $s_n\ge C_1\log E$. This gives an interval, possibly empty, since $s_n$ decreases. On each nonempty interval choose a single iteration count as follows:

- $n\le 6X$: take $N=\lfloor\kappa_1 C_1\log X\rfloor$. Admissibility follows from $H\delta\gtrsim C_1\log X$ for fixed $C_1$ and sufficiently large $X$.
- $n>6X$: take $N=\lfloor\kappa_1 n^{3/2}/X\rfloor$, since $\delta=1$ throughout.

A single small absolute $\kappa_1>0$ works. Write $P_n=n^{3/2}X^{-1/6}$, comparable to $HB$ throughout. Take $C_1$ large enough that $P_n2^{-N}$ is uniformly small. By (21), growth requires
$$
 \mathrm{dist}(\Theta_N,\pi\mathbb Z)
 \lesssim (P_n2^{-N})^{1/2}.
$$
The phase traverses $O(1+P_n)$ periods by (22) and its speed is at least a constant times $P_n/X$. Dividing measure by $X$, the contribution of this degree is thus $O((P_n2^{-N})^{1/2})$, also for short restricted intervals.

The sum up to $6X$ is $O(X^{5/3-\kappa_1 C_1(\log 2)/2})$, made $o(1)$ by choosing $C_1$ sufficiently large. Above $6X$ the summands are bounded by a polynomial in $n$ times $\exp(-c_1\sqrt n)$ for some absolute $c_1>0$. Their sum tends to zero. The same summability for each fixed large $X$ gives only finitely many growing degrees almost surely, by the first Borel–Cantelli lemma. Cover the high-energy axis by countably many such dyadic intervals.

This finishes the upper bound in Theorem 2. It gives no universal cutoff outside the exceptional sets.

\newpage

# 10. Verifying finite examples

The finite checks are independent of the limiting arguments. For $a,b$ as in Section 1 factor
$$
 \begin{aligned}
 R^2(E-U(R))&=(R-a)(b-R)P(R),\\
 P(R)&=R^3+(a+b+1)R^2\\
 &\quad +(a^2+ab+b^2+a+b)R+1/(ab).
 \end{aligned}
$$
Matching the top three coefficients and the constant leaves at most a quadratic with zeros at $0,a,b$. All coefficients of $P$ are positive.

Put $R=a+(b-a)\sin^2\theta$ on the outgoing half-cycle, $0\le\theta\le\pi/2$. Then
$$
 \frac{d\tau}{d\theta}=\frac{2\sqrt E}{\sqrt{P(R)}},\qquad
 \frac{dt}{d\theta}=\frac{\sqrt2 R^{5/2}}{\sqrt{P(R)}}.
$$
In the rational coordinate $t_*=\tan\theta/(1+\tan\theta)$ let
$$
 d_0=(1-t_*)^2+t_*^2,\quad u=a(1-t_*)^2+bt_*^2,\quad
 p=d_0^3 P(u/d_0).
$$
Since $dt_*/d\theta=d_0$, $(dt_*/d\tau)^2=p/(4Ed_0)$. On a step $t_*=(i+\xi)/m$, $0\le\xi\le1$, (4) becomes $A_0 y_{\xi\xi}+B_0 y_\xi+C_0 y=0$ with polynomial coefficients
$$
 \begin{aligned}
 A_0&=p d_0^2 u^2,\\
 B_0&=(p_\xi d_0-p(d_0)_\xi)d_0u^2/2,\\
 C_0&=4E d_0^3u^2 Q/m^2,\quad r=\sqrt E\,u/d_0.
 \end{aligned}
$$
These are the three polynomials in the function **equation**.

\newpage

## Residual certificate

For each initial unit column of $(y,y_\xi)$ the checker proposes a polynomial $g$ of degree at most 32 by a Taylor recurrence. Its initial data are exact. No remainder estimate from that recurrence is assumed. Compute the entire residual
$$
 z=A_0g''+B_0g'+C_0g
$$
and use the sum of absolute coefficients $\|\cdot\|_1$ to bound polynomials on $[0,1]$. With $l_0$ the constant coefficient of $A_0$ minus the sum of absolute values of the other coefficients, require $l_0>0$. Both endpoint errors are at most
$$
 \frac{\|z\|_1}{l_0}
 \exp\left(1+\frac{\|B_0\|_1+\|C_0\|_1}{l_0}\right)
$$
by variation of constants in the vector infinity norm. The two turning radii are enclosed by sign brackets. All bounds and matrix products use real balls.

For the resulting half-period matrix $M$, reflection gives full transfer $JM^{-1}JM$ with $J=\mathrm{diag}(1,-1)$. Indeed the endpoint states differ from $(y,y')$ by positive diagonal rescalings that commute with $J$ and cancel at the common turn. Thus
$$
 D_n=\frac{M_{11}M_{22}+M_{12}M_{21}}{\det M}.
$$
It would be incorrect to assume $\det M=1$ in the step coordinate.

## Independent check

The second program integrates $(f,R^3\dot f)$ over $0\le\theta\le\pi$, without using reflection or $Q$. It uses $\dot R^2=2(E-U)/R^3$ and the original radial equation. All 16 classifications agreed; the numerical half-traces were within $5.1\times10^{-9}$ of the centers of the certified $10^{-8}$ bins. The numerical comparison is diagnostic only.

\newpage

# References and scope

1. S. Hilgenfeldt, D. Lohse and M. P. Brenner, [Phase diagrams for sonoluminescing bubbles](https://arxiv.org/abs/chao-dyn/9608005v1), especially (2.1) and (2.16). The former is the inviscid shape equation. Their phase diagrams use a driven, dissipative model.
2. V. A. Bogoyavlenskiy, [Single-bubble sonoluminescence: Shape stability analysis of collapse dynamics in a semianalytical approach](https://arxiv.org/abs/physics/0009049v1), Phys. Rev. E 62 (2000), 2158, especially (17) and the violent-collapse approximation.
3. NIST DLMF, [Section 12.2](https://dlmf.nist.gov/12.2#E3) and [Section 12.14](https://dlmf.nist.gov/12.14), particularly (5), (7), (17)–(23) there; [Section 5.15](https://dlmf.nist.gov/5.15#E1) for the trigamma series.

## Other close comparisons

K. Peng, W. Qu and C. Li, [cryogenic liquids](https://doi.org/10.1016/j.ultsonch.2024.106987), compare maximum disturbance amplitudes over collapse, including high degrees. K. Klapcsik, [dual-frequency excitation](https://doi.org/10.1016/j.ultsonch.2021.105684), and K. D. Hattori and T. Yamamoto, [harmonic waves](https://doi.org/10.1016/j.ultsonch.2025.107444), study stability for acoustic forcing. See also Brenner, Lohse and Dupont, [onset of sonoluminescence](https://arxiv.org/abs/chao-dyn/9504011v2).

We found no earlier statement or resolution of (2). This is our question about a conservative specialization. It does not predict the disappearance of light in trapped bubbles or include dissipation, finite sound speed, translations, or nonlinear saturation.

**Credit.** Xinglang Zhang and Zhiqing Cui, equal contributions. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, verification and preparation. See the accompanying guide for reproduction and licensing.

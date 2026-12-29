# Clustering at the bubble instability edge

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Equal contributions, 29 December 2026. Addendum to *The last growing ripple on a freely pulsating bubble* (the accompanying main note). This replaces the earlier question. We thank the Physics Commons maintainers for suggesting sharper reflection and moment estimates.

## 1. Revised question and result

Use the equations in Section 1 of the main note. For $E$ uniform on $[X,2X]$, put one point at
$$
 t_n=c\frac{n-\sqrt2 E}{\sqrt E}-\tfrac12\log E-\log\frac{2}{\pi c},
 \qquad c=\pi/\sqrt A,\quad A=7\sqrt2/2,
$$
for each distinct integer degree $n\ge2$ with $|D_n(E)|>1$. Write $N_X(I)$ for the count in $I$. The old tail bound makes all counts above fixed thresholds finite almost surely for large $X$.

**Question.** For every finite family of pairwise disjoint intervals $(a_j,b_j]$, with $-\infty<a_j<b_j\le+\infty$, do the counts converge jointly in distribution to independent Poisson variables with means $e^{-a_j}-e^{-b_j}$? We include the unbounded final interval and take $e^{-\infty}=0$.

**First moment theorem.** For each fixed real $a$,
$$
 \lim_{X\to\infty}\mathbb E N_X((a,\infty))=e^{-a}.
 \tag{A1}
$$
In fact the counts above $a$ can be replaced in mean absolute error $o(1)$ by explicit shrinking phase tests given below. We prove this result for review. We use the main note's analytic estimates and give a higher precision treatment of the bounce. We do not claim a second moment theorem or the proposed limiting law.

The proposed law would imply a standard Gumbel distribution for the top point: the probability of no point above $a$ would tend to $\exp(-e^{-a})$. This is on an additive $\sqrt E$ degree scale, smaller than the leading displacement $\sqrt E\log E$ in the earlier question. It is important that no independent phase shifts are inserted.

## 2. One more term in the bounce

Fix $C$ large enough for the final summation in Section 9 of the main note. Work with $t_n\ge a$ and $s=s_n\le C\log E$; thus $s$ is positive and of order $\log E$. All estimates below are uniform there. Write $\mathcal L$ for an unspecified fixed power of $1+\log E$; powers may change. Use (4)–(7) of the note and set
$$
 \epsilon=E^{-1/2},\quad d=(AE)^{1/4},\quad z=d\tau,\quad
 K=E^{1/16},\quad \lambda=2s/\sqrt A .
$$
We have on $|z|\le 3K$
$$
 \begin{aligned}
 V=Q/d^2&=z^2+\lambda+\epsilon(C_4 z^4+C_2 z^2+C_0)
       +O(\epsilon^2\mathcal L(1+|z|)^6),\\
 C_4&=-4\sqrt2/(3A^{3/2}),\qquad C_2=11s/(2A),\\
 C_0&=(11/4+3\sqrt2 s^2/2)/\sqrt A.
 \end{aligned}\tag{A2}
$$
Indeed $r=\cosh\tau+O(E^{-2})$ near zero on a fixed complex neighborhood by the analytic radial equation with its even data. Insert $r^2=1+\tau^2+\tau^4/3+O(\tau^6+E^{-2})$ into (5), using $n=\sqrt2 E+s\sqrt E$. This also gives the remainder bound on complex disks, hence derivative estimates on smaller disks by Cauchy.

Choose
$$
 \begin{aligned}
 T(z)&=z+\epsilon(\alpha z^3+\beta_1 z),&
 \alpha&=C_4/8,&
 \beta_1&=(C_2-6\alpha\lambda)/4,\\
 \nu&=\lambda+\epsilon(C_0-2\beta_1\lambda-3\alpha).
 \end{aligned}
$$
Here $T(z)$ denotes only the change of variable, not the half period. The exact pullback of $Y_{TT}+(T^2+\nu)Y=0$ by $y=Y(T)/\sqrt{T'}$ has coefficient
$$
 \widehat V=T'^2(T^2+\nu)+T'''/(2T')-3(T''/T')^2/4 .
$$
The first correction gives $8\alpha z^4+(4\beta_1+6\alpha\lambda)z^2+2\beta_1\lambda+3\alpha$ before the change of parameter. Hence $V-\widehat V$ is bounded by the remainder in (A2). We have $T'=1+o(1)$, $T/z=1+o(1)$ on the whole disk (by continuation at zero). In the weighted states of Section 4 of the main note the transformed Weber transfers are bounded, since the weights for $z,\lambda$ and $T,\nu$ are comparable and the extra shear from $T''$ is bounded. Thus replacing the exact equation between $-K$ and $K$ by the pullback costs at most
$$
 O(\epsilon^2\mathcal L K^6)=O(E^{-5/8}\mathcal L)
$$
in transfer norm, by integrating the potential error divided by the weight as in Section 4.

## 3. Matching in the same states

For an equation with coefficient $q$ in any given coordinate, define
$$
 w_0=\sqrt q,\quad w_{j+1}=\sqrt{q+\mathcal D(w_j)},\quad
 w[q]=w_3
$$
with (7) in that coordinate. Use real positive branches. At the cuts $z=\pm K$ let $W=w[T^2+\nu]$ in the Weber coordinate and pull back its states by using $T'W(T)$ as frequency in $z$. Direct differentiation gives equality of the two $Z$ states, including the shear term. Constant rescaling between $z$ and $\tau$ only adds a common scalar in states when the frequency is rescaled accordingly.

Here are details justifying the precision of the matching. In a complex disk of radius a small constant times $K$ around each cut, $V$, $\widehat V$ and $T'^2(T^2+\nu)$ are close to $K^2$ within a fixed small fraction. Pass to finitely many nested disks, keeping final radius comparable to $K$. Cauchy estimates as in Section 8 bound each iteration's Lipschitz constant in the previous frequency by $O(K^{-4})$ and its sensitivity to changing $q$ by $O(1/K)$ in absolute norm. The first factor follows from two derivatives on scale $K$ and two divisions by frequencies of size $K$.

The pulled frequencies start at $T'\sqrt{T^2+\nu}$. This differs from $\sqrt V$ by $O((\epsilon+\epsilon^2 K^6)\mathcal L/K)$, since the Schwarzian contribution is $O(\epsilon\mathcal L)$. From the first iteration onward the pulled frequencies iterate with coefficient $\widehat V$, by the identity
$$
 \mathcal D(T'W(T))=T'^2\mathcal D(W)(T)
             -T'''/(2T')+3(T''/T')^2/4.
$$

After three iterations the relative difference between $w[V]$ and $T'W(T)$ is
$$
 O(\mathcal L [\epsilon K^{-14}+\epsilon^2 K^4]).
$$
The derivative of the absolute difference costs at most an additional factor $O(1/K)$ by Cauchy. By (7) the state mismatch is within the same relative bound in operator norm. In particular it is $o(E^{-1/2})$.

**Propagation errors.** On the Weber tails $|T|\ge T(K)$ the integrated residual for $W$ is $O(K^{-14})$. On the exterior of the physical bounce it is $O(K^{-14}+E^{-7/2}\log E)$ for $w[Q]$. To check, on disks of radius comparable to $l$ with frequency of size $P_*$ the first relative correction is $O((lP_*)^{-2})$. Each further correction gains this same factor by the nested disk estimate. The residual divided by the frequency is then $O(P_*(lP_*)^{-8})$ after three iterations. On the Weber tails take $l=P_*=|T|$. From the physical cut up to a small fixed $\tau$ use $z$ with $l=P_*=|z|$: the analytic quadratic minimum and $z^2\gg\log E$ give the disk bounds by (4)–(5). Away from that minimum use the main note's fixed $\tau$ or reverse-time disks, $l\asymp1$, $P_*\asymp\sqrt E r$, and (6). Reflection gives the other half. These estimates concern a fixed number of derivatives and do not use a formal series summed to all orders.

## 4. An explicit phase test at the last modes

Let $\omega(k,\nu)$ be the phase of (9) of the main note evaluated with positive endpoint $k$ and $p=-\nu/2$. Put
$$
 \begin{aligned}
 k&=T(K),\qquad
 \chi=\omega(k,\nu)-
   \int_k^\infty[W(t)-t-\nu/(2t)]\,dt,\\
 \Psi(n,E)&=\int_{K/d}^{2T_{\rm half}-K/d}w[Q](\tau)\,d\tau+2\chi,
 \end{aligned}\tag{A3}
$$
where $T_{\rm half}$ is the half period in $\tau$. The integral defining $\chi$ converges since its integrand is $O(\mathcal L t^{-3})$. Propagating the Weber basis **backwards** from infinity now leaves this phase, with error $O(K^{-14})$ instead of dropping the integral. The normalization at infinity is unchanged since $W/\sqrt{t^2+\nu}\to1$ with the corresponding shear difference tending to zero. As in (9)–(11), the full transfer in the cut states is, up to $O(E^{-5/8}\mathcal L)$ in matrix norm,
$$
 P(\Psi-\chi)
 \begin{pmatrix}0&-h\\1/h&0\end{pmatrix}
 P(\chi),\qquad h=\sqrt{1+e^{-\pi\nu}}-e^{-\pi\nu/2}.
$$

It is essential to use the determinant here. Write a real $2\times2$ matrix as the complex map $Z\mapsto uZ+v\overline Z$ on the coordinate plane. Determinant one gives $|u|^2-|v|^2=1$ and the half-trace is $\Re u$. Thus growth is equivalent to
$$
 \operatorname{dist}(\arg u,\pi\mathbb Z)<\arctan|v|.
$$
In the displayed approximation $u=i e^{-i\Psi}\sqrt{1+e^{-\pi\nu}}$ and $|v|=e^{-\pi\nu/2}$. Both angle and width are stable up to the matrix error. Replacing $\nu$ by $\lambda$ **in the width only** costs $O(E^{-1}\mathcal L)$ here since $e^{-cs}=O_a(E^{-1/2})$. Also $\arctan z=z+O(z^3)$ near zero. Consequently growth is sandwiched between the tests
$$
 \operatorname{dist}(\Psi,\pi/2+\pi\mathbb Z)
 <e^{-cs}\ \pm E^{-3/5}.
 \tag{A4}
$$
The narrower test implies growth and growth implies the wider one for all sufficiently large $E$. A negative width denotes an empty test. This does not follow from an additive trace error of that size.

## 5. Energy averaging

At fixed integer $n$ the derivative of (A3) satisfies
$$
 -\partial_E\Psi
 =\frac{\sqrt{\beta/2}}{3E^2}B(I+o(1))
 \asymp X^{1/3},\qquad E\in[X,2X],
 \tag{A5}
$$
with $B=E^{5/6}$, $I$ as in (18) of the main note, and $\beta=(n-1)(n+1)(n+2)$.

To see this, take $\zeta=\log E$. From the section $r=2$ to the outer turn and back, the proof of (22) applies verbatim to three iterations: $H\asymp\sqrt E$ and this outer part uses a fixed parameter disk. This gives the displayed leading term by (18). On the segment between the cut and $r=2$ use the inner estimate (14), valid here since $\delta=n/E-\sqrt2\asymp E^{-1/2}\log E$ and the proof needs only a fixed positive multiple in this comparison. The $\zeta$ derivative of the integral is $O(\sqrt E/\delta)$ by Cauchy and the moving endpoints, hence $o(E^{4/3})$.

For $\chi$, $\nu=O(\log E)$, $\partial_\zeta\nu=O(\sqrt E\mathcal L)$ and $|\partial_\zeta k|=O(K\mathcal L)$. The gamma phase derivative with respect to its real parameter is $O(1+\log(2+|\nu|))$ by Stirling's formula. On complex parameter disks of radius one about $\nu$, the same tail expansion $W(t)=t+\nu/(2t)+O(\mathcal L t^{-3})$ holds by the fixed iteration estimates, so the derivative of the remainder is integrably bounded by Cauchy. This gives $\partial_\zeta\chi=O(\sqrt E\mathcal L+K^2\mathcal L)=o(E^{4/3})$, proving (A5).

For each $n$ restrict energy by $t_n>a$ and $s_n\le C\log E$; this is a single interval, possibly empty. Divide it by full $\pi$-turns of $\Psi$ and at most two partial turns. On full turns of length $O(X^{-1/3})$ the speed varies by a factor $1+o(1)$ by (A5), uniformly. Also $|\partial_E s_n|=O(X^{-1/2})$, so $e^{-cs_n}$ has relative variation $o(1)$. Trapping the phase arc by fixed inner and outer arcs on each turn shows that the fraction in the central test of (A4) is $(2/\pi)e^{-cs_n}(1+o(1))$. The fraction where it could differ from true growth is $O(X^{-3/5})+o(1)e^{-cs_n}$. Partial turns cost $O(X^{-1/3})$ in energy length per degree. Summed over $O(X)$ degrees and normalized by $X$, this is $o(1)$. There are $O(\sqrt X\log X)$ degrees in the band at each energy, so the total contribution of $O(X^{-3/5})$ also vanishes.

At fixed energy the mesh in $t_n$ is $c/\sqrt E$ and
$$
 \frac{2}{\pi}e^{-cs_n}=\frac c{\sqrt E}e^{-t_n}.
$$
Its sum over the band tends uniformly to $e^{-a}$ by a geometric sum, taking $C>1/(2c)$. Above the band the **sum** of normalized instability measures is $o(1)$ by the final estimates of Section 9, so this controls the mean discarded count, not merely the probability of a nonempty tail. This proves (A1) and the mean absolute error assertion with the central width in (A4).

## 6. What the proposed route leaves open

The remark on #11443 suggests a sharper reflection estimate and first and second moments over energy. We used the former idea for (A1). At a threshold with a diverging expected count, small relative variance could imply that at least one mode grows. At the present threshold the expectation stays finite. Even **exact** first and second factorial moment measures of a Poisson process would not determine the answer.

For example, on $(0,\infty)$ put no points or two points with probabilities $1/2,1/2$, sampling the locations independently from the density $e^{-t}$ in the two-point case. On $(-\infty,0]$ use an independent Poisson process with intensity $e^{-t}dt$. This has the proposed first and second factorial moment measures even across disjoint intervals, since both $\mathbb E N$ and $\mathbb E[N(N-1)]$ on the positive half are 1. But its positive-half void probability is $1/2$, not $e^{-1}$. This example concerns the logical sufficiency of moment information only.

In the actual problem all tests are functions of a single energy. Controlling one phase and pairwise differences does not establish cancellation for arbitrary integer combinations of three or more phases. The reduction (A4) puts this issue at explicit window widths, with phase corrections retained. It leaves open both clustering and the joint law.

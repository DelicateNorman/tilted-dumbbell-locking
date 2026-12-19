# When can two tilted dumbbells lock?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

19 December 2026 UTC. Equal problem proposers. New question and partial results for review.

**Question.** Two rigid segments with point masses at their ends orbit under the four exact Newtonian attractions. Can they rotate together at a nondegenerate energy minimum without lying on a common line? Yes, as shown below. *How balanced can their end masses be?*

Let $\eta$ be the lightest fractional tip mass, each tip measured as a fraction of **its own body's** mass. Let $\eta_*$ be the supremum of $\eta$ for disjoint noncollinear relative equilibria with positive definite reduced amended Hessian, across all masses, lengths and nonzero angular momenta. Section 1 fixes the conventions.

**Open target.** Locate $\eta_*$ within a certified interval of width $10^{-4}$ (one basis point of body mass). For review we obtain only
$$
                         0.01013<\eta_*\le 1/4.                                \tag{1}
$$
The lower bound is an asymmetric configuration with exactly stationary angles. The upper bound rules out such locking for *all* systems in which neither body's heavy tip outweighs its light tip by more than three to one.

![An explicit energy minimum. The upper panel is to scale. The lower panel expands the vertical coordinate to show the gap and the centers. Percentages are rounded within each body.](orbit.png){width=95%}

This is a question about a rigid planar model. The rods have zero thickness, cannot cross and are not subject to contact forces. Their circumscribing disks need not be disjoint. A linearly stable saddle would not qualify.

\newpage

## 1. Mechanical model

Normalize $G=1$ and total mass to 1. The body masses are $z,1-z$ with $0<z<1$. For half-lengths $a,b>0$, use tip weights $(1-p,p)$ and $(1-q,q)$, where $0<p,q<1$. For independent draws of the tips, their signed coordinates relative to the respective centers of mass are
$$
 \alpha\in\{-2ap,2a(1-p)\},\qquad \beta\in\{-2bq,2b(1-q)\}.
$$
Let $e,f$ be directed unit vectors along the rods, $R$ the vector from center A to center B and $r=|R|$. With the indicated weights write
$$
 d=R+\beta f-\alpha e,\quad k=|d|^{-3},\quad
 s_A^2=E\alpha^2=4a^2p(1-p),\quad s_B^2=E\beta^2=4b^2q(1-q).
$$
Only disjoint closed segments are allowed, so $r>0$. Remove translations and divide energy and angular momentum by the reduced mass $z(1-z)$. With scaled angular momentum $L\ne0$ the amended potential is
$$
 V=-E|d|^{-1}+\frac{L^2}{2I},\qquad I=r^2+B,\qquad
 B=\frac{s_A^2}{1-z}+\frac{s_B^2}{z}.                                       \tag{2}
$$
Indeed $z(1-z)I$ is the moment of inertia about the common center. Minimizing kinetic energy at fixed angular momentum gives common rigid rotation. Internal pair energies are constant. See also [1, Ch. 2 and Sec. 5.3].

Use three shape coordinates: vary $R$ to $(1+t)R$ and independently rotate $e,f$ by $u,v$. This fixes the overall rotation. Require a critical point of (2) with Hessian positive definite in $(t,u,v)$ at zero. At stationarity the squared rotation rate $\Omega=L^2/I^2>0$ satisfies
$$
                               E(kd)=\Omega R .                               \tag{3}
$$
The transverse equation follows as well as the radial one, since rotating $R$ alone is equivalent to counter-rotating both rods. The target is $\sup\min(p,1-p,q,1-q)$ for these critical points with the two supporting lines distinct.

**Eliminating a body mass.** For fixed geometry and tip fractions, changing $z$ while resetting $L=I\sqrt{\Omega}$ preserves criticality. Only the $tt$ entry of the Hessian changes: its centrifugal contribution is $\Omega r^2(4r^2/I-1)$. This is largest at
$$
                 z=s_B/(s_A+s_B),\qquad B=(s_A+s_B)^2,
$$
by Cauchy–Schwarz. Thus the optimal split suffices for a search and loses no strictly positive Hessians.

\newpage

## 2. Inverse construction and lower bound

Let the supporting lines meet at the origin. Prescribe the four tip positions $x_0e,x_1e,y_0f,y_1f$, with
$$
  (x_0,x_1,y_0,y_1,e\cdot f)=(0.3853,1,0.3526,0.7958,0.999185) .             \tag{4}
$$
These decimals are exact. All axial coordinates are positive, so neither closed segment contains the intersection. Set $e=(1,0)$, $f=(c,\sqrt{1-c^2})$, $c=e\cdot f$. Use $x,y$ for random tip coordinates, $X=Ex,Y=Ey$, so $R=Yf-Xe$, $\alpha=x-X$, $\beta=y-Y$. Write
$$
 (|y_j f-x_i e|^{-3})_{ij}=\begin{pmatrix}A&C\\ D&F\end{pmatrix},
 \qquad
 \frac{p}{1-p}=-\frac{x_0(A-C)}{x_1(D-F)},\qquad
 \frac{q}{1-q}=-\frac{y_0(A-D)}{y_1(C-F)}.                                  \tag{5}
$$
For (4) both right sides are finite positive. The first choice makes $E_x(kx)$ independent of the selected $y$; the second makes $E_y(ky)$ independent of $x$. These are exactly the zero torque equations $E(kx\beta)=E(ky\alpha)=0$, since the directions are not parallel. Multiplying the first constant by $Y$ and the second by $X$ gives $E(kxy)$ in each case. Thus
$$
       \Omega=E(ky)/Y=E(kx)/X=((1-q)y_0 A+q y_1 C)/Y
$$
is positive and gives (3). This proves exact stationarity, not just a small gradient.

Choose the optimal $z$ of section 1 and $L=I\sqrt\Omega$. For clarity, let $J$ denote counterclockwise quarter-turn. The tip-pair contribution to the gravitational Hessian, before expectation, is
$$
 k\left(T_i\cdot T_j-3\frac{(d\cdot T_i)(d\cdot T_j)}{|d|^2}
         +\delta_{ij}C_i\right),\qquad
 \begin{aligned}
 T&=(R,-\alpha Je,\beta Jf),\\
 C_i&=(0,\alpha d\cdot e,-\beta d\cdot f)_i .
 \end{aligned}
$$
This follows by differentiating $-|d|^{-1}$ twice. Add only the $tt$ contribution in section 1. The Arb calculation in `verify.py` gives
$$
 \begin{gathered}
  0.01289<1-p<0.01290,\quad 0.01013<1-q<0.01014,\\
  \Delta_1>0.179,\quad \Delta_2>0.00106,\quad \Delta_3>3.08\cdot10^{-8},
 \end{gathered}
$$
where the $\Delta_i$ are leading minors in the stated order. Sylvester's criterion proves (1)'s lower bound. The direct energy calculation in `audit.py` checks this in a different gauge.

\newpage

## 3. Necessary separation for a minimum

We now prove the upper bound. All inequalities from here on are analytic. Assume a qualifying noncollinear orbit with $p,q\in[1/4,3/4]$.

**Parallel lines.** Orient the rods in the same direction $e$. Write $R=De+hJe$ with $h\ne0$. Simultaneously rotate the two rods, fixing $R$. With $w=\beta-\alpha$, the first derivative is $h E(kw)$, hence $E(kw)=0$. The second derivative is
$$
                -D E(kw)-3h^2 E(k w^2/|d|^2)<0 ,
$$
since $w$ has nonzero variance. This excludes the parallel case, independently of masses.

**Intersecting lines.** Use $x,y,X,Y$ as in section 2, now allowing signed tip coordinates. The torques still vanish and (3) gives
$$
                   E(kx)=\Omega X,\qquad E(ky)=\Omega Y .
$$
The pure A swing has second derivative
$$
 \begin{aligned}
 V_{uu}
   &=E\{k\alpha(cy-X)\}
         -3(1-c^2) E\{k\alpha^2 y^2/|d|^2\}\\
   &=X^2(Ek-\Omega)-3(1-c^2)E\{k\alpha^2 y^2/|d|^2\}.
 \end{aligned}\tag{6}
$$
Here the $cy$ term drops out by torque balance. Therefore $X\ne0$ and $Ek>\Omega$. Exchanging rods gives $Y\ne0$.

Now translate one center relative to the other in two Cartesian directions, holding both directions fixed. The full Hessian at a critical point is positive off the common rotation direction, which has nonzero angular entries. Thus its restriction to these translations is positive definite. The planar Laplacian of $-|d|^{-1}$ is $-k$, while the second term in (2) has Laplacian $\Omega(4r^2/I-2)$. Positivity of the trace forces
$$
             \Omega(4r^2/I-2)>Ek>\Omega,\qquad r^2>3B .
$$
In particular $r>\sqrt{3}(s_A+s_B)\ge 3(a+b)/2$. The centers of mass are within $a/2,b/2$ of the geometric midpoints of their rods. Consequently the distance $D_m$ between those midpoints satisfies
$$
                                  D_m>a+b .                                    \tag{7}
$$
We derived this separation; it is not an assumption on all configurations.

\newpage

## 4. Torque balance versus angular curvature

The intersection cannot lie on both closed segments. Label the rods so that B misses it, and orient B to have $0<y_0<y_1$. If both miss it, choose $b\le a$. Orient A to give $c\ge0$, and use a reflected frame if necessary so $f=ce+sJe$, $s=\sqrt{1-c^2}>0$. Reversing a rod also exchanges its tip fractions. Let $m,n$ be the signed coordinates of the two geometric midpoints. Thus $y_0=n-b$, $y_1=n+b$.

For each fixed B tip $y$, set
$$
 \zeta=cy-m,\qquad h=sy,\qquad
 d_0^2=h^2+(\zeta+a)^2,\quad d_1^2=h^2+(\zeta-a)^2,\qquad
 W=3\int_0^1[(1-u)d_0^2+u d_1^2]^{-5/2}du .
$$
In particular $d_1^{-3}-d_0^{-3}=2a\zeta W$, including at $\zeta=0$. Average the first and second angular derivatives over the A tips. Since $E_x(\alpha k)=s_A^2\zeta W$, the resulting derivatives divided by $s_A^2$ are
$$
        -h\zeta W,\qquad (cy-X)\zeta W-3h^2[pd_0^{-5}+(1-p)d_1^{-5}].          \tag{8}
$$
The reversed weights in the bracket come from $\alpha^2$.

**Endpoint estimate.** Put $A=d_0^{-5},B'=d_1^{-5}$. Weighted arithmetic-geometric mean gives $W/3\le\int_0^1 A^{1-u}(B')^u\,du$. This integral is at most $(A+4\sqrt{AB'}+B')/6$ by the single-panel Simpson inequality (nonnegative fourth derivative). For example, center the exponential on the interval and integrate its series: the nonconstant even powers on $[-1,1]$ have mean at most $1/3$, and the odd powers cancel. Since $1/4\le p\le3/4$,
$$
                       3[pA+(1-p)B']\ \ge\ (3/4) W .
$$
Indeed at $p=1/4$ the slack against $3/4$ times the Simpson average, before multiplying by 3, is $[(\sqrt A-2\sqrt{B'})^2+B']/8$; swap the endpoints at $p=3/4$.

Give the two $y$ values probability weights proportional to their original weights times $h^2W$, and denote their mean operator by $E_*$. Put $t=\zeta/h$. By (8), torque requires $E_*t=0$. If $c=0$, then $m=0$ and (8) has negative second derivative. Otherwise $m=cy_*$ for some $y_0<y_*<y_1$, with $t_0<0<t_1$. Since
$$
 \frac{cy-X}{h}=(1-X/m)c/s+(X/m)t,\qquad E_*t^2=-t_0t_1,
$$
positive curvature in (8) requires
$$
                              (X/m)(-t_0t_1)>3/4 .                             \tag{9}
$$

\newpage

## 5. The two possible geometries

**Both rods miss the intersection.** Here $m>a$ and $b\le a$, so $X/m\le 1+a/(2m)\le3/2$. View B from the geometric midpoint of A. The two rays lie on opposite sides of the positive normal $Je$; their deviations from it are $\arctan(-t_0)$ and $\arctan t_1$. Their sum $\delta$ satisfies
$$
                         \delta\le2\arcsin(b/D_m)<\pi/3
$$
by the disk centered on B's midpoint with radius $b$, using (7). For positive angles with sum $\delta<\pi/2$, the product of the tangents is maximized at equal angles: it is $(\cos(\text{difference})-\cos\delta)/(\cos(\text{difference})+\cos\delta)$. Hence $-t_0t_1\le\tan^2(\delta/2)<1/3$, contradicting (9).

**The intersection lies on A, possibly at a tip.** Here $0<m\le a$. Since $y_*<y_1<2n$,
$$
        D_m^2=m^2+n^2-2cmn=n^2+m^2(1-2n/y_*)<n^2.
$$
Thus $y_0=n-b>a$ by (7). If $X\le0$ then (9) already fails. Otherwise
$$
 \begin{aligned}
  (X/m)(-t_0t_1)
   &= \frac{Xm(y_*-y_0)(y_1-y_*)}{(y_*^2-m^2)y_0y_1}\\
   &\le\frac{Xm(y_1-y_*)}{(y_*+m)y_0y_1}.
 \end{aligned}
$$
Here $y_*-m>y_*-y_0$ and
$$
 \frac{Xm}{y_*+m}\le\frac{m(m+a/2)}{a+m}\le\frac{3a}{4}.
$$
The middle expression is maximal at $m=a$ by monotonicity of both factors $m/(a+m)$ and $m+a/2$. Since $y_0>a$ and $(y_1-y_*)/y_1<1$, this again contradicts (9). This exhausts the cases, proving the upper bound.

**Scope.** The same reasoning excludes a positive definite reduced Hessian even at the three-to-one boundary. It gives a non-strict upper bound on the supremum. We did not rule out linear stability at a saddle. The translation test is planar; the three-dimensional harmonic kernel would have a different trace.

\newpage

## 6. A four-variable search suffices

We give some further reductions for the open target. They do not require the quarter-mass hypothesis.

1. A qualifying equilibrium persists under sufficiently small changes of $p,q,L$, holding the lengths and body split fixed, by the implicit function theorem on the three shape equations. Disjointness, noncollinearity and positive definiteness are open conditions. By (1) the supremum is not attained: at any maximizer with value below $1/2$ one could move both fractions slightly toward $1/2$.
2. The parallel case is excluded by section 3. Orient as in section 4 with B missing the intersection. The torque argument up to $m=cy_*$ uses no lower bound on tip fractions: (8) still excludes $c=0$, since both weights are positive. Thus $m>0$ and $x_1=m+a>0$. If $x_0\ne0$, both odds in (5) are forced. For instance $D=F$ would require $A=C$, hence $cx_1=n=cx_0$, impossible. Similarly $C=F$ would force $A=D$ and $cy_0=m=cy_1$.
3. If $x_0=0$, torque at B forces $D=F$, so $n=cx_1=2ac$. Fix both lengths, body split and $p$. Such exceptions, with this labeling, give at most a curve in the $(q,L)$ plane: $x_0=0,x_1=2a,y_j=2ac\pm b$, and $q$ is fixed by (5)'s second equation since its denominator cannot vanish. Equation (3) gives $L=\pm I\sqrt{\Omega}$. These formulas are smooth on their open domains with positive distances, $y_0>0$, admissible fractions and $\Omega>0$. Their images have planar measure zero (cover the domains by countably many compact subintervals). At a given exception B stays clear of the intersection in a neighborhood. The implicit function theorem thus approximates the exceptional point by regular ones; relabeling or reflection only gives finitely many conventions. In particular a search for the **supremum** can omit this singular chart.

Scale to $x_1=1$ and take $x_0,y_0,y_1,c$ as search variables. Indeed rescaling all lengths by $h>0$ and $L$ by $\sqrt h$ scales (2) by $1/h$ in corresponding coordinates. Check disjointness, (5), (3), the optimal split and the Hessian. For signed $x_0$ one must still check $X\ne0$ and positivity of the rate, and the sign restrictions of section 4. This reduction does not compactify the search; the limits of nearly parallel rods, vanishing lengths or tip distances, and singular denominators require care.

All tests are semialgebraic: use positive auxiliary variables for the distances, square roots and inverse powers. Thus the bounded supremum is a real algebraic number by real quantifier elimination. This observation by itself yields no narrow numerical enclosure.

\newpage

## 7. Checks and relation to prior work

[1] studies the same exact tip interactions. It treats collinear, perpendicular and pairwise balanced families, with numerical work on bifurcations and stability. In particular the statement in the abstract about stability should be read with the families actually treated in mind. Our example has unequal tips on **both** rods, and does not challenge the analysis of any specific symmetric branch. Our derivation uses direct differentiation of (2), not a characteristic polynomial for linear stability.

[2] finds gravity-gradient alignment at energetic stability in a second-order moment model. In the present witness the center separation is about 0.204 and the longer rod has length 0.6147. The exact short-range forces matter. Nothing here contradicts a theorem about the truncated potential. [3] addresses counting in a large-angular-momentum regime, not this optimization.

**Independent computation.** The input in (4) determines exact algebraic masses and speed. The interval program encloses square roots and evaluates the Hessian directly from the three infinitesimal displacements, without a root finder. It rejects collinearity, inadmissible odds, an inflated lower bound and a changed body split that loses definiteness.

For an independent numerical check we solved for the mass fractions by matching the two tips' transverse accelerations on each rod. We computed $L$ from the total inertia and the center acceleration and differentiated the unscaled amended energy with A horizontal, the two Cartesian components of $R$ and the relative angle as variables. At stationarity the derivative of this change of gauge from $(t,u,v)$ has rows
$$
 (R_1,R_2,0),\qquad (R_2,-R_1,0),\qquad (0,-1,1).
$$
Pulling back the physical Hessian by this matrix and dividing by $z(1-z)$ recovers all three leading minors. The 90-decimal numerical check is diagnostic; the strict bounds use the interval calculation and the analytic stationarity identities.

**References**

[1] J. Morey, [Relative Equilibria of Dumbbells Orbiting in a Planar Newtonian Gravitational System](https://arxiv.org/abs/2307.01935v1), University of Minnesota thesis (2022), posted 2023. Chapters 2 and 5, especially equations (5.3.1)–(5.3.4), and section 6.2.

[2] D. J. Scheeres, [Stability of the planar full 2-body problem](https://doi.org/10.1007/s10569-009-9184-7), Celestial Mechanics and Dynamical Astronomy (2009).

[3] R. Moeckel, [Counting relative equilibrium configurations of the full two-body problem](https://doi.org/10.1007/s10569-018-9817-9), Celestial Mechanics and Dynamical Astronomy (2018).

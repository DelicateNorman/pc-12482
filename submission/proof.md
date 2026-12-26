---
title: "A real analytic Lorentz billiard without periodic triangles of either sign"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-12482"
---

# Result

We settle the period-three part of [PC-12482](https://openrsi.foundation/openrsi-physics/commons/p/PC-012482/), concerning a Lorentz analogue of Birkhoff's theorem [1,2]. In contrast with the triangular families in ellipses [3], **no combinatorial type of nonsingular spacelike or timelike triangle is forced**. The universal lower bound for each is zero, realized simultaneously on the same oval. We leave higher periods open.

Use null coordinates $u=x+y$, $v=x-y$, so the metric is $du\,dv$. Use ordinary Euclidean angles and support functions in this coordinate plane. Set
$$
 h_\delta(\theta)=1+\frac{\delta}{4}\sin(4\theta),\qquad
 e_\theta=(\cos\theta,\sin\theta),\qquad
 P_\delta(\theta)=h_\delta e_\theta+h_\delta' e_\theta'.
$$

**Theorem.** For all sufficiently small nonzero real $\delta$, the oval $P_\delta$ admits no nonsingular three-periodic billiard trajectory of either non-null sign.

Indeed $P_\delta'=(1-15\delta\sin(4\theta)/4)e_\theta'$, so for $|\delta|<4/15$ this is a real analytic strictly convex oval of positive curvature, with outward unit normal $e_\theta$. One can also see the support property by differentiating $P_\delta(\theta)\cdot e_\alpha$ and locating its unique maximum at $\theta=\alpha$. The quarter-turn $(u,v)\mapsto(-v,u)$ preserves the oval and negates the metric. It therefore preserves the reflection law and exchanges the two signs. It suffices to exclude spacelike triangles.

# A single function on a boundary arc

Write $A\prec B$ for strict increase of both null coordinates. For such pairs define
$$
 d(A,B)=\sqrt{(B_u-A_u)(B_v-A_v)}.
$$
In a spacelike triangle every pair is comparable, so we can label the three vertices $A\prec B\prec C$ up to cyclic shift and reversal. Their perimeter is
$$
 \mathcal P=d(A,B)+d(B,C)+d(A,C).
$$
A billiard triangle must be stationary for this perimeter on the boundary. Indeed the derivative at an impact pairs the incoming minus outgoing Lorentz unit velocities with the boundary variation in the Lorentz metric. Reflection makes that derivative zero. Conversely at a non-null tangent the stationary condition equates tangential components and the unit norms give equal absolute normal components. The two chords point into opposite half-spaces when oriented as incoming and outgoing, so the normal components reverse.

At $B$ the ordinary outward normal has opposite-sign components since it has positive dot product with $B-A$ and negative dot product with $C-B$. Central symmetry, followed by reordering if needed, lets us take
$$
 B=P_\delta(\pi-t),\qquad 0<t<\pi/2.
$$
At $A,C$ stationarity forces the normals to point into the southwest and northeast quadrants respectively. For example the ordinary gradient at $A$ has two negative components and negative dot product with $B-A$. Thus these are the two turning arcs and $B$ is the middle impact on one of the two remaining arcs.

For this fixed $B$ there is **at most one** stationary pair $A,C$ in those quadrants. In fact $\sqrt{uv}$ is concave on the positive quadrant, by its Hessian, so $\mathcal P$ is concave in the pair on the convex set of points in the closed table with $A\prec B\prec C$. At a stationary pair on the oval, the two gradients are positive multiples of the respective outward normals. The concave upper tangent bound and strict convexity of the table give a strict loss at every other feasible pair. This also shows that the Hessian in the two boundary angles is negative definite at such a pair. The ambient Hessian is nonpositive and the two curvature terms on the diagonal are strictly negative.

We will construct stationary pairs in the two turning variables for every $t$ and all sufficiently small $|\delta|$. Denote their perimeter by $U(t,\delta)$. Every spacelike billiard triangle then requires $U_t=0$. We prove a strict sign for this derivative, including arbitrarily near the two ends.

# The stationary family on the circle

At $\delta=0$ use
$$
 B=(-\cos t,\sin t),\qquad
 G=\begin{pmatrix}1&-\sqrt3\\-\sqrt3&1\end{pmatrix}.
$$
Take $A,C$ at the two intersections of the unit circle with $(GB)\cdot X=1$. More explicitly they are
$$
 A=(-\cos a,-\sin a),\qquad C=(\sin c,\cos c),
 \qquad c=a(\pi/2-t),
$$
where $a=a(t)$ is the solution of
$$
 \alpha\cos a-\beta\sin a=1,\qquad
 \alpha=\cos t+\sqrt3\sin t,\quad \beta=\sin t+\sqrt3\cos t.
$$
For $0<t<\pi/2$, $\alpha>1$ and the left side decreases to $\cos(2t)<1$ at $a=t$. Thus $0<a<t$. By symmetry $0<c<\pi/2-t$, giving the required strict order. The solutions are analytic through the ends with $a(0)=0$, $a(\pi/2)=\pi/6$.

All three pairs $X,Y$ of distinct vertices satisfy $X^t GY=1$. To check the remaining pair, write $N=GB$, $D=N\cdot N=4+2\sqrt3\sin(2t)$ and let $JN$ be its quarter-turn. The intersections are
$$
                     \frac{N\pm\sqrt{D-1}\,JN}{D}.
$$
Since $G^3=3G^2-2I$, one has $N^tGN=3D-2$. Also $(JN)^tG(JN)=2D-N^tGN$, giving $A^tGC=1$.

At $X=(u,v)$ the two incident chords have positive slopes $m_1,m_2$, distinct by strict convexity. For a chord of slope $m$, its other endpoint is
$$
             Y=X-\frac{2(u+mv)}{1+m^2}(1,m).
$$
Substitution into $X^t GY=1$ gives
$$
 (u+mv)^2=\sqrt3\,m,\qquad
 m_1m_2=u^2/v^2,\qquad m_1+m_2=(\sqrt3-2uv)/v^2.
$$
The ordinary gradient of one increasing chord length at its higher endpoint is $(\sqrt m,1/\sqrt m)/2$, with opposite sign at its lower endpoint. The sum of the gradients at each vertex is therefore
$$
                       \nabla_X\mathcal P=\frac{3^{1/4}}{2uv}\,X .       \tag{1}
$$
Indeed at $A,C$ the two terms have equal sign and $(\sqrt{m_1}+\sqrt{m_2})^2=\sqrt3/v^2$. At $B$ their signs differ and $(\sqrt{m_1}-\sqrt{m_2})^2=\sqrt3/v^2$. The slope of $AB$ exceeds that of $BC$, since the normal $B$ pairs positively with $B-A$ and negatively with $C-B$. This fixes the sign in (1).

Thus the circle family is stationary in all three angles. In particular $U_t(t,0)=0$. On every compact subinterval of the open $t$ interval, the negative definite turning Hessian and the implicit function theorem give analytic stationary turning pairs for small $|\delta|$. Uniqueness glues the local solutions.

# Resolving the merging vertices

The preceding compact-interval argument alone would allow trajectories to survive near lightlike tangencies. We prove that $U$ extends analytically to both endpoints near $\delta=0$, with
$$
                        U_t(0,\delta)=U_t(\pi/2,\delta)=0 .             \tag{2}
$$
At the left end set
$$
 A=P_\delta(\pi+a),\qquad B=P_\delta(\pi-t),\qquad
 C=P_\delta(\pi/2-c),\qquad a=t+t^2 w .
$$
For $t>0$ consider $\mathcal P$ as a function of $t,w,c,\delta$. At $(t,\delta)=(0,0)$ we have $A=B=(-1,0)$, $c_0=\pi/6$. The two noncollapsing lengths extend analytically there. For the remaining one the quotients
$$
             \frac{B_u-A_u}{t^3},\qquad \frac{B_v-A_v}{t}
$$
extend analytically in all variables. Indeed $P_{\delta,u}'(\pi)=0$ and the quadratic terms at $-t$ and $a=t+t^2w$ agree through order two. At $t=\delta=0$ the quotients are $-w,2$ respectively. Near any fixed $w<0$ their product has a positive analytic square root. Hence $d(A,B)$ extends as $t^2$ times this square root. For small positive $t$ in this neighborhood, $A\prec B\prec C$.

Use the stationary equations
$$
                   t^{-2}\mathcal P_w=0,\qquad \mathcal P_c=0 .
$$
Both left sides extend analytically. The change of $A$ in $w$ has a factor $t^2$, and the collapsed length has the same factor. At $t=\delta=0$ the second equation is stationarity in $c$ of $2\sqrt{(1+\sin c)\cos c}$. It has a nondegenerate maximum at $c_0$ and is independent of $w$. At $c=c_0$ the first equation becomes
$$
                  -\frac{1}{\sqrt{-2w}}+\frac{3^{1/4}}{2}=0 .
$$
The second term is the derivative of $d(A,C)$ with respect to $a$ at the collision. The solution $w_0=-2/\sqrt3$ is simple. The triangular Jacobian is invertible. The implicit function theorem now gives analytic $w,c$ near $(0,0)$ in $(t,\delta)$. For $t>0$ this is a true stationary pair since $a_w=t^2>0$. By uniqueness it agrees with the preceding interior construction wherever both are defined.

At $t=0$, the velocities of $A$ and $B$ at fixed $w,c$ are opposite, so the linear contributions from the two noncollapsing lengths cancel. The collapsed length has no linear term, and stationarity eliminates derivatives of the implicit variables. This proves the left identity of (2). The isometry $(u,v)\mapsto(-v,-u)$ sends the oval for $\delta$ to the one for $-\delta$ and replaces $t$ by $\pi/2-t$ after reordering. This gives the right endpoint as well. Compactness now supplies one common interval of parameters about zero.

# A first variation with one sign

Let $V(t)=U_\delta(t,0)$. Since the circle triple is stationary in every angle, only the normal velocity of each vertex contributes. The support-function change gives normal velocity $\sin(4\theta)/4=uv(u^2-v^2)$ at the unit circle point $(u,v)$. Using (1),
$$
 V(t)=\frac{3^{1/4}}{2}\sum_{X=A,B,C}(X_u^2-X_v^2)
     =\frac{3^{1/4}}{2}\cos(2t)
                     \left(1+\frac{4(D-2)}{D^2}\right).                \tag{3}
$$
For the second equality, $N_u^2-N_v^2=-2\cos(2t)$ and the quarter-turn negates this difference. Substitute the two intersection points. The formula extends by continuity to the endpoints.

Write $s=\sin(2t)$ and $H(D)=1+4(D-2)/D^2$. Then $D=4+2\sqrt3\,s$, $H(D)\ge1$ and $H'(D)=4(4-D)/D^3\le0$. Differentiating (3) gives
$$
                 V'(t)\le-3^{1/4}\sin(2t)
                       \qquad (0\le t\le\pi/2).
$$
Finally $U_t(t,\delta)-\delta V'(t)$ has $C^1$ norm in $t$ bounded by $C\delta^2$ on the closed interval by the analytic extensions and the circle identity. It vanishes at both ends by (2) and (3). Its modulus is therefore at most $C'\delta^2\sin(2t)$. For all sufficiently small nonzero $\delta$, $U_t$ has strict sign opposite to $\delta$ throughout the open interval. This rules out all spacelike triangles and, by the quarter-turn, all timelike triangles.

# References

1. B. Khesin and S. Tabachnikov, [Pseudo-Riemannian geodesics and billiards](https://arxiv.org/abs/math/0608620), Problem 3.9 and the circle model in Section 5.
2. S. Tabachnikov, [A Baker's Dozen of Problems](https://amj.math.stonybrook.edu/pdf-Springer-final/014-0001-3.pdf), Section 3.
3. A. K. Adabrah, V. Dragović and M. Radnović, [Periodic billiards within conics in the Minkowski plane and Akhiezer polynomials](https://arxiv.org/abs/1906.04911v2), Section 4.1.

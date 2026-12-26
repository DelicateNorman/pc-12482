# Development and checks for PC-12482

## Scope

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012482/) was open on December 26, 2026. The accepted contribution index and searches of public issues under both number formats and the subject did not return earlier work on this question. We read [Khesin and Tabachnikov, Problem 3.9 and Section 5](https://arxiv.org/abs/math/0608620), [Tabachnikov, Section 3](https://amj.math.stonybrook.edu/pdf-Springer-final/014-0001-3.pdf) and [Adabrah, Dragović and Radnović, Section 4.1](https://arxiv.org/abs/1906.04911v2). The last reference gives the two triangular caustic parameters within an ellipse. Further searches on periodic Lorentz and Minkowski billiards found no proof of a universal triangle statement for general smooth ovals. We make no exhaustive priority claim.

The question allows an oval showing that a type is not forced. Our negative result covers every type for $n=3$ and both non-null signs. We impose no restrictions on the winding or the number of hits on an arc. For a spacelike triangle strict ordering of **all three** vertices in null coordinates is automatic. It would be incorrect to impose this for arbitrary longer trajectories. The quarter-turn in the proof acts in null coordinates and sends the metric to its negative. It exchanges the two classes on the same oval.

## Development

The singular limit of a fixed middle impact at a lightlike tangent was the main difficulty. For fixed middle impact the sum of the three lengths is concave in the other two points on the feasible convex set. Thus the stationary family on a circle determines the unique pair of turnarounds. Its two merging vertices suggest resolving the shorter edge before using a perturbation. The choice of a support function instead of a radial graph fixes the singular directions as the parameter changes. A normal displacement proportional to $uv(u^2-v^2)$ cancels the denominator of each of the three normal weights. This gives a tractable first-order calculation and an exchange of spacelike and timelike families.

## Independent checks at the singular ends

In the circle incidence equation $\alpha\cos a-\beta\sin a=1$, put $a=t+t^2w$. Its left side minus one has coefficient $-2-\sqrt3 w$ at order two. This recovers $w_0=-2/\sqrt3$ independently of differentiating the perimeter. For the general support function the radius of curvature is $1-15\delta\sin(4\theta)/4$. Integrating the tangent vector near $\pi$ gives
$$
 B_u-A_u=(10\delta-w)t^3+O(t^4),\qquad B_v-A_v=2t+O(t^2).
$$
The symbolic calculation checks these coefficients, the two nonzero diagonal entries of the limiting system, the symmetry carrying one endpoint to the other, and the chord and moment identities. The derivative in (3) also factors exactly as
$$
 -V'(t)=3^{1/4}\sin(2t)
 \left(1+\frac{4(D-2)}{D^2}+\frac{48\cos^2(2t)}{D^3}\right).
$$
In particular it has simple zeros at the two endpoints. The proof controls the differentiated error there. A uniform estimate only on the undifferentiated perimeter would leave a possible family of residual critical points near the ends.

## Replay by ray slopes

For a tangent of slope $\tau$ in null coordinates, reflection sends a vector $(a,b)$ to $(b/\tau,\tau a)$, by fixing the tangent and negating the Lorentz normal. Hence two incident spacelike slopes have product $\tau^2$. Using $B-A=(u,v)$, $C-B=(x,y)$, solve the two equations
$$
 \begin{aligned}
 v(v+y)\sin^2 a-u(u+x)\cos^2 a&=0,\\
 y(v+y)\cos^2 c-x(u+x)\sin^2 c&=0
 \end{aligned}
$$
directly, with turning normal angles $\pi+a,\pi/2-c$. The program rescales by the corresponding endpoint distances cubed. The remaining reflection requires $vy\tan^2 t/(ux)=1$. Normals were checked to be in the allowed quadrants and both coordinate increments were required to be positive. The program also computes the derivative independently by centered differences of the reoptimized lengths in 16 cases.

At 140 decimal digits the 23 unperturbed circle controls satisfy all three laws. The 92 perturbed configurations use both parameter signs, magnitudes $10^{-4}$ and $10^{-22}$, and positions down to $10^{-15}$ radians from either singular end. All fail the remaining reflection equation with the predicted sign. The computed derivative divided by $-\delta\sin(2t)$ stays above one. The experiments are local tests of formulas. No specific numerical parameter threshold for the full oval is certified by them.

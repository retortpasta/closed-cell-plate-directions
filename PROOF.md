# How many wall orientations does a closed-cell periodic membrane need?

**Yusuke Saito**

Consider a union of complete, equally spaced parallel membrane planes for each of $m$ distinct unoriented normals. The union has three independent translational periods. All walls have the same stable isotropic elastic material. Thickness may differ between families. They are bonded where they meet. Elasticity is the linear membrane energy per nominal solid volume in the dilute limit. We count global directions, with parallel planes, including oppositely oriented normals, treated as one family.

**Theorem.** The exact isotropic membrane tensor requires at least seven wall directions, and seven suffice. Six directions suffice to converge arbitrarily closely to it with periodic closed-cell structures, but no sequence using at most five directions does so. Arbitrary approximation here means convergence of the entire normalized elastic tensor at fixed constituent constants. The statement places no bound on the ratio of a period to a wall spacing.

## Elastic energy and direction moments

Let $w_i>0$ be the normalized amount of wall material in family $i$, with $\sum w_i=1$. To leading order its unnormalized volume fraction is thickness divided by spacing. Write $n_i$ for its unit normal, $Q_i=n_i n_i^\mathsf{T}$ and $P_i=I-Q_i$. On symmetric matrices use $A:B=\operatorname{tr}(AB)$. Set
$$
M H=\sum_i w_i(Q_i:H)Q_i,\qquad D=\sum_i w_iQ_i=M I .
$$
For homogeneous symmetric strain $H$, the energy of family $i$ is
$$
q_i(H)=\mu \operatorname{tr}[(P_i H P_i)^2]
 +\frac{\lambda_2}{2}\bigl[\operatorname{tr}(P_i H)\bigr]^2 .
$$
Here and below the second trace is squared **after** taking the trace. The two membrane Lamé coefficients obey $\mu>0$ and $\mu+\lambda_2>0$. On each periodic plane the integral of a periodic fluctuation's tangential symmetric gradient vanishes. Completing the square for the quadratic energy gives $\sum_i w_i q_i(H)$ as the effective energy. A common affine displacement on all planes attains it, including at intersections. This argument uses full sheets and the membrane model.

Polarizing this energy against $I$ gives $(\mu+\lambda_2)[\operatorname{tr}(H)-D:H]$. Isotropy therefore forces $D=I/3$, since $\operatorname{tr}D=1$. Expanding $q_i$ using $P_i=I-Q_i$ then leaves the single direction-dependent quadratic form $(\mu+\lambda_2/2)\, H:MH$. Its coefficient is positive. The underlying fourth-order tensor $M_{abcd}=\sum_i w_i n_{ia}n_{ib}n_{ic}n_{id}$ is fully symmetric. An isotropic such tensor is a multiple of the symmetric fourth power of the Euclidean metric because its quartic polynomial is constant on the unit sphere. Contracting twice gives $\sum_{a,b}M_{aabb}=1$, hence the multiple is fixed. Equivalently the target is
$$
M_* H = \frac{\operatorname{tr}(H) I+2H}{15}.
$$
Conversely $M=M_*$ implies $D=I/3$ and isotropic elastic energy. An equivalent convergence statement follows by compactness. For a fixed maximum family count, weights and directions range over a compact set if zero limiting weights are allowed. The energy coefficients are continuous in these data. A convergent sequence of normalized energies tending to the isotropic target has a subsequence of design data converging to a design with $M=M_*$.

## Why five cannot approach isotropy

The six-dimensional space of symmetric $3\times3$ matrices has the trace direction and its traceless orthogonal complement. On these spaces $M_*$ has eigenvalues $1/3$ and $2/15$. Each summand in $M$ has rank one. For at most five families there is a unit $H$ with $MH=0$, and
$$
\|M-M_*\|_{\rm op}\ge\|(M-M_*)H\|\ge 2/15.
$$
The norm is the operator norm for the Frobenius inner product. This bound measures the error in the fourth moment. The compactness argument above excludes convergence in the elastic tensor as well.

## Every exact six-direction solution has the icosahedral angles

Suppose there are six directions and $M=M_*$. In the six-dimensional space, the vectors $u_i=\sqrt{w_i} M_*^{-1/2}Q_i$ satisfy $\sum_i u_i\otimes u_i=I_6$. A square matrix whose product with its transpose is identity is orthogonal. Therefore the $u_i$ form an orthonormal basis. Since
$$
M_*^{-1}H=\tfrac{15}{2}H-\tfrac32\operatorname{tr}(H)I,\qquad
Q_i:Q_j=(n_i\cdot n_j)^2 ,
$$
the diagonal and off-diagonal equations give respectively
$$
w_i=1/6,\qquad (n_i\cdot n_j)^2=1/5\quad(i\ne j).
$$
This reproduces the classical six icosahedral axes. We next use the angles themselves to prove that no choice of spacings or oblique period basis realizes these six directions by complete periodic plane families.

## Why six cannot attain exact isotropy with a translation lattice

For a family of planes $n\cdot x=s+kd$, every period vector $t$ has $n\cdot t/d\in\mathbb Z$. A translation preserves each individual family because normals of different families are distinct. In reciprocal coordinates of *any* rank-three period lattice, each normal line consequently has a rational representative.

Fix $n_0$ and choose signs with $n_0\cdot n_i=1/\sqrt5$ for the other five normals. Project them along $n_0$ onto $n_0^\perp$. They have equal projected length, and after normalization their mutual dot products are
$$
(\sqrt5-1)/4=\cos(72^\circ),\qquad
(-\sqrt5-1)/4=\cos(144^\circ).
$$
With one projection fixed, the four remaining points must occupy the four distinct positions at angles $\pm72^\circ,\pm144^\circ$. Label them $p_0,\ldots,p_4$ in cyclic order, with angular increment $\theta=72^\circ$. In the plane write $[a,b]$ for a determinant in a common basis. Consider the projective invariant
$$
R=\frac{[p_0,p_2][p_1,p_3]}{[p_0,p_1][p_2,p_3]}
 =\frac{\sin^2(2\theta)}{\sin^2(\theta)}
 =4\cos^2(\theta)=\frac{3-\sqrt5}{2}.
$$
All four rescalings and any change of basis cancel. Projection along $n_0$ is an isomorphism from the quotient vector space $\mathbb R^3/\mathbb R n_0$ to the perpendicular plane. In reciprocal-lattice coordinates the rational axis $n_0$ gives this quotient a two-dimensional rational structure. If the five normal lines were rational then each projected line would have a rational representative in a rational quotient basis. Its four-determinant ratio would be rational, contradicting the displayed value. This works for oblique periods and independently variable spacings. A Euclidean fivefold-symmetry argument alone would not rule out asymmetric spacings.

## A known seven-direction realization

Take the three coordinate axes and the four unoriented body diagonals $(1,\pm1,\pm1)$. Give each axis weight $2/15$ and each diagonal weight $3/20$. The signs kill odd mixed moments. The diagonal fourth moments are $2/15+(4\cdot3/20)/9=1/5$, and the paired mixed moments are $(4\cdot3/20)/9=1/15$. This is the target $M_*$.

Use planes $m\cdot x\in\mathbb Z$ with the primitive integer vectors just listed, so the construction is $\mathbb Z^3$-periodic. The coordinate planes already enclose bounded cubes, and the other walls subdivide them. The normal spacings are 1 and $1/\sqrt3$. Taking diagonal thickness $9/(8\sqrt3)$ times axial thickness realizes the weights. Overall thickness can be chosen arbitrarily small. This is the standard combination of cubic and body-diagonal plate sets. The upper construction has historical precedence. The lower-bound proof applies to every permitted period lattice.

## A six-direction periodic sequence

For positive coprime integers $p,q$, take the six integer normals
$$
(0,q,\pm p),\quad(q,\pm p,0),\quad(\pm p,0,q).
$$
All have length $\sqrt{p^2+q^2}$. Use the corresponding planes $m\cdot x\in\mathbb Z$, with uniformly thin plates of equal thickness, giving equal material weights. Three independent normals bound each chamber between neighboring planes of those three families. Their slab intersection is bounded. This ensures closed cells, including for the six-direction periodic examples. Thickness for each member of a sequence may be rescaled to maintain a desired dilute nominal fraction.

The second moment is always $I/3$. For any $i\ne j$, the fourth mixed moment is $p^2q^2/[3(p^2+q^2)^2]$. Thus its error $\delta=M_{iijj}-1/15$ is
$$
\delta=-\frac{(p^2-pq-q^2)(p^2+pq-q^2)}{15(p^2+q^2)^2}.
$$
Each $M_{iiii}-1/5=-2\delta$. On trace matrices, traceless diagonal matrices and off-diagonal symmetric matrices the error operator has eigenvalues $0,-3\delta,2\delta$, respectively. Therefore $\|M-M_*\|_{\rm op}=3|\delta|$. Taking $p=F_{k+1},q=F_k$, $F_1=F_2=1$, gives $p^2-pq-q^2=(-1)^k$, since the Fibonacci update negates this expression. Consequently the moment error is of order $q^{-2}$, approaches zero, and is positive in norm for every finite pair. At $p/q=13/8$ it is $209/271445$. Elastic energy converges uniformly over unit macroscopic strains by the energy formula above.

The exponent is also sharp for this cyclic family as a function of the largest Miller index $H=\max(p,q)$. By symmetry take $p=H\ge q$. The integer $p^2-pq-q^2$ cannot vanish. Also $p^2+pq-q^2\ge H^2$ and $(p^2+q^2)^2\le4H^4$, so every pair obeys $\|M-M_*\|_{\rm op}\ge1/(20H^2)$. Consecutive Fibonacci pairs attain at most $2/(5H^2)$ since their first factor has magnitude $1$. Successive Fibonacci numbers have ratio at most $2$, giving order $H^{-2}$ for the best error at a prescribed index budget in this family.

In fact one can solve the finite integer budget exactly. Set $p_k=F_{k+1}$, $q_k=F_k$. For each integer $L\ge1$ choose the largest $k\ge1$ with $p_k\le L$. In the cyclic family, among coprime positive $q\le p\le L$, the unique optimum is $(p_k,q_k)$, with error

$$
E_k=\frac{p_k^2+p_kq_k-q_k^2}{5(p_k^2+q_k^2)^2}.
$$

For $L=1$ this is immediate. Otherwise $q_{k-1}/p_{k-1}$ and $q_k/p_k$ bracket $\alpha=(\sqrt5-1)/2$. Indeed the sign of $1-r-r^2$ at these fractions alternates. The fractions have determinant of magnitude one by the Fibonacci recurrence. A reduced fraction strictly between any such neighbors has denominator at least the sum of theirs, because its integer numerator-denominator vector is a positive integer combination of the two neighbor vectors. Here that sum is $p_{k+1}>L$. The function $r^2/(1+r^2)^2$ is strictly increasing on $0<r<1$, so on each side of $\alpha$ the absolute error increases with distance from $\alpha$. It remains to decide between the two endpoints.

Take a Fibonacci pair $(p,q)$, set $r=q/p$, $S=p^2+q^2$ and $B=p^2+pq-q^2$, and let a prime denote the next pair $(p+q,p)$. Then $1/2\le r\le1$, $B'=p^2+3pq+q^2\le5p^2\le5B$, and $S'/S=(2+2r+r^2)/(1+r^2)\ge5/2$ because $(1-r)(3r-1)\ge0$. The Cassini relation gives $E=B/(5S^2)$, hence $E'/E\le4/5<1$. The later endpoint wins strictly. Allowing $p<q$ adds its coordinate interchange, which yields the same moment error.

For an ordinary isotropic metal with Poisson ratio $\nu$ in plane stress, $\lambda_2=2\mu\nu/(1-\nu)$. On any traceless strain the target energy is $(7\mu+\lambda_2)\|H\|_F^2/15$. The second moment is isotropic throughout the cyclic sequence, so the largest relative error $\max_{H\ne0}|W(H)-W_*(H)|/W_*(H)$ is $15\|M-M_*\|_{\rm op}/(7-5\nu)$. A traceless diagonal strain attains it. At $p=13$, $q=8$ and $\nu=0.3$ this is $6270/2985895$, about $0.2100$%.

## Scope and historical context

Wang, Groen and Sigmund discuss two periodic seven-set structures in 2021, suggesting that they probably use the fewest families attaining near-optimal isotropic stiffness. They also investigate different multi-load objectives. This note gives a precise distinction in the idealized isotropic tensor problem. Its approximation metric is specified above, with no tolerance on individual moduli predefined. The known six-family quasiperiodic and seven-family periodic designs, the icosahedral design, and golden-ratio crystal approximants are precedents. The analysis imposes neither a cubic unit cell nor equal family weights on the lower bounds. It concerns complete periodic wall planes. It does not determine the minimum for curved, perforated, bent or finite wall patches in real manufactured foams, nor evaluate trapped-gas pressure or buckling.

- [Wang, Groen & Sigmund, plate optimality (2021)](https://doi.org/10.1016/j.cma.2021.113778)
- [Wang & Sigmund, quasiperiodic optimal structures (2020)](https://doi.org/10.1016/j.eml.2019.100596)
- [Wang, Groen & Sigmund, periodic bar structures (2019)](https://doi.org/10.1016/j.eml.2019.03.004)
- [Yamada, Takakura & Yamamoto, Fibonacci cubic approximants in crystallography](https://doi.org/10.1107/S2053273324008568)

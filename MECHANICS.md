# From wall directions to the effective membrane energy

## Assumptions and exact cell calculation

The metal is linearly elastic and isotropic with Young modulus $E_s>0$ and $-1<\nu<1/2$. Family $i$ consists of complete equally spaced flat parallel membranes of thickness $t_i$, spacing $d_i$, and unit normal $n_i$. Let $\phi=\sum_i t_i/d_i$ and $w_i=(t_i/d_i)/\phi$. This nominal measure counts the area of each family separately and is the leading-order solid fraction as all walls become thin. A rank-three translation lattice preserves the structure, and the planes have a common compatible displacement at intersections. Geometric closure concerns the bounded components between the walls. The pores contribute no pressure, and the model retains membrane strain at infinitesimal loading.

For a prescribed symmetric macroscopic strain $H$, put $P_i=I-n_in_i^T$. The affine tangential strain on the plate is $P_iHP_i$. The local plane-stress quadratic energy at tangential strain $D$ is

$$
q(D)=\mu\|D\|_F^2+\frac{\lambda_2}{2}(\operatorname{tr}D)^2,\qquad
\mu=\frac{E_s}{2(1+\nu)},\quad \lambda_2=\frac{E_s\nu}{1-\nu^2}.
$$

The energy is positive definite on tangential symmetric strains because $\mu>0$ and $\mu+\lambda_2>0$. In a period cell a complete wall wraps back on itself on a flat two-torus. Its tangential lattice has rank two because its normal is proportional to a reciprocal-lattice covector. The mean tangential gradient of any periodic displacement fluctuation on that torus vanishes. Junctions may cut the torus into facets, but the matching displacement traces make internal boundary terms cancel. Jensen's inequality, applied separately to each torus, bounds its energy below by the energy at its affine mean strain. The affine displacement itself is compatible across every junction. Hence the periodic minimum equals

$$
W(H)=\phi\sum_i w_i\,q(P_iHP_i).
$$

This calculation requires actual continuous planes. Bending at a fold, finite joint volumes, plastic collapse and trapped-gas stiffness involve different terms.

## Why the fourth moment is the test

For a single normal $n$, let $a=n^THn$. Then
$\|PHP\|^2=\|H\|^2-2n^TH^2n+a^2$ and
$\operatorname{tr}(PHP)=\operatorname{tr}H-a$.
Let $M_2=\sum_iw_i n_i n_i^T$ and $M(H)=\sum_iw_i (n_i^THn_i)n_i n_i^T$. In the bilinear polarization of $W/\phi$, pairing $I$ with $H$ yields
$(\mu+\lambda_2)(\operatorname{tr}H-M_2:H)$.
If the effective energy is invariant under every rotation, its bilinear pairing with $I$ is proportional to $\operatorname{tr}H$. As $\operatorname{tr}M_2=1$, it follows that $M_2=I/3$.

With this second moment fixed the only remaining direction-dependent term is
$c\,H:M(H)$, where $c=\mu+\lambda_2/2>0$. Its fourth-order tensor is fully symmetric. Invariance under every rotation therefore forces its diagonal quartic form in a vector $v$ to be proportional to $\|v\|^4$. Polarization and double contraction fix the unique normalized isotropic operator
$M_*(H)=(2H+\operatorname{tr}(H)I)/15$.
Conversely $M=M_*$ gives $M_2=M(I)=I/3$ and isotropic energy. The minimizing counts apply to approximation of the normalized energy as well. At any fixed stable $\nu$, convergence to the target energy forces $M_2\to I/3$ by the bilinear identity and then $M\to M_*$ by the expansion above. This avoids equating numerical errors measured on two different tensors.

## The elastic target and a quantitative example

Write $W_*=\lambda_{\rm eff}(\operatorname{tr}H)^2/2+\mu_{\rm eff}\|H\|^2$. Direct substitution gives

$$
\frac{\mu_{\rm eff}}{\phi}=\frac{7\mu+\lambda_2}{15},\qquad
\frac{\lambda_{\rm eff}}{\phi}=\frac{2\mu+6\lambda_2}{15},\qquad
\frac{K_{\rm eff}}{\phi}=\frac{4(\mu+\lambda_2)}9 .
$$

These are the dilute flat-plate values used for optimal isotropic stiffness in the cited works. The preceding derivation computes an effective membrane energy. Applying it to a metal foam requires specifying a constituent Poisson ratio, solid fraction and loading regime. [Wang and Sigmund (2020)](https://doi.org/10.1016/j.eml.2019.100596) · [Wang, Groen and Sigmund (2021)](https://doi.org/10.1016/j.cma.2021.113778)

Take the six equal-weight normals proportional to cyclic permutations of $(0,q,\pm p)$, with $p,q$ consecutive Fibonacci numbers. The second moment is exactly $I/3$. With
$\delta=p^2q^2/[3(p^2+q^2)^2]-1/15$, the fourth-moment difference has eigenvalues $0$ on the scalar strain, $-3\delta$ on the diagonal traceless strain, and $2\delta$ on the off-diagonal strain. Thus the maximum relative energy discrepancy over nonzero strains is

$$
\max_{H\ne0}\frac{|W(H)-W_*(H)|}{W_*(H)}
=\frac{3c|\delta|}{(7\mu+\lambda_2)/15}.
$$

Indeed the difference vanishes on the scalar strain, where the target stores nonnegative energy. The maximum on the deviatoric strains is attained by any nonzero diagonal traceless strain. With $\nu=1/3$, the target Young modulus is $E_s\phi/2$. At $p:q=13:8$ the fourth-moment operator error $3|\delta|$ is $209/271445$. The maximum relative energy discrepancy is $45/16$ times that value, approximately **0.217%**. This number measures the elastic energy discrepancy of the ideal wall model.

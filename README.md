# How many wall directions does an isotropic periodic plate foam need?

**Yusuke Saito · 3 December 2026**

[日本語解説](README.ja.md) · [Research note (PDF)](paper/main.pdf) · [Proof](PROOF.md) · [Literature](SOURCES.md)

**Seven directions are necessary and sufficient for exact isotropic elasticity. Six suffice to approach the same isotropic tensor with arbitrarily small error.** Five or fewer have a positive error floor. These thresholds concern a three-dimensional, triply periodic thin-wall model of a closed-cell material.

A direction means one family of complete, equally spaced, parallel walls. Opposite normals describe the same family. Three independent families already confine every gas region within a bounded parallelepiped. The extra families determine how the wall material carries loads. Walls share the same isotropic constituent, and family thicknesses and spacings may vary. The analysis compares leading-order membrane tensors at the same nominal wall volume fraction.

![A bounded chamber of the seven-family arrangement and convergence of the six-family approximations](figures/threshold.svg)

## What changes between five, six and seven?

| Families | Result in the model |
| ---: | --- |
| At most 5 | The fourth-moment operator has rank at most 5. Its distance to the normalized isotropic target is at least $2/15$ in operator norm. |
| 6 | Exactness forces six equally weighted icosahedral axes. These axes cannot belong to the reciprocal directions of a common period lattice. Periodic choices of six directions can approach them arbitrarily closely. |
| 7 | Three coordinate-axis normals and four body-diagonal normals give a periodic exact example. Each axis family receives $2/15$ of the wall material and each diagonal family $3/20$. |

The rank calculation takes place on the six-dimensional space of symmetric $3\times3$ strain matrices. For a unit wall normal $n$ and family weight $w$, its contribution to the fourth-moment operator is $H\mapsto w(n^{\mathsf T}Hn)nn^{\mathsf T}$. In the six-family equality case a planar projection of the directions contains a regular pentagon. Four projected lines have an irrational cross ratio. In any period lattice, including an oblique one, these projected directions have rational coordinates in a suitable basis and therefore rational cross ratios. This rules out six for exact equality. [Geometric proof](PROOF.md)

For a periodic six-family sequence, take the vectors $(0,q,\pm p)$ and their two cyclic coordinate permutations as wall normals. Successive Fibonacci ratios $p/q$ approximate the golden ratio. Every vector has the same length, so the six families may use the same wall thickness and spacing. The normalized fourth-moment operator error at $p/q=13/8$ is exactly $209/271445$. At a constituent Poisson ratio of $1/3$, this is a worst-case relative strain-energy error of **0.21655%** over all nonzero strains. [Mechanical derivation](MECHANICS.md)

## Optimal integer wall normals at a fixed resolution

Suppose the largest component of any primitive wall normal is at most the integer $H$. Within the six-direction cyclic design above, the unique best choice with $p\ge q$ is the last consecutive Fibonacci pair whose larger member is at most $H$. For $13\le H\le20$ the optimum is $13:8$ throughout. At $H=21$ it switches to $21:13$. Adjacent Fibonacci ratios bracket the target slope. Every reduced fraction strictly between them needs a denominator at least as large as the sum of their denominators. The proof also shows that the error strictly decreases at each switch and that the optimal error scales as $\Theta(H^{-2})$. [Finite-budget proof](PROOF.md)

## Which historical question does this answer?

In 2021 Wang, Groen and Sigmund suggested that seven families might be the smallest number allowing a periodic plate lattice to reach near-optimal isotropic stiffness. The seven-family example and the six-family quasiperiodic geometry both have precedents. A related 2019 truss paper also stated a seven-family threshold for bars. Here “arbitrarily near” means convergence of the entire normalized tensor, allowing each approximant to be slightly anisotropic. The source's optimization over arbitrary prescribed load cases is a separate question. This unrefereed note supplies a proof for the complete-plane model and a quantitative approximation sequence. [2021 paper](https://doi.org/10.1016/j.cma.2021.113778) · [Prior results and scope](SOURCES.md)

## Reproduce

From the repository root, run the independent Python checker using the standard library.

~~~sh
python3 -B verify.py
python3 -B model.py --max-index 20
~~~

The verifier checks all 81 fourth-moment components of the exact design, the cross-ratio obstruction, and all 79,852 primitive pairs up to index 512. The full argument for arbitrary indices is in the proof. [Verification workflow](https://github.com/retortpasta/closed-cell-plate-directions/actions/workflows/verify.yml)

[Model](model.py) · [LaTeX source](paper/main.tex) · [Code license](LICENSE) · [Text and figure license](LICENSE-docs)

## Physical scope

This is a model of the metal wall skeleton under infinitesimal strain. It treats the walls as uninterrupted plane-stress membranes and omits internal gas pressure, wall bending, buckling, plastic crushing and finite-thickness joint effects. An irregular foam, a curved wall or a periodically mirrored assembly with kinks can have different mechanics. No specimen was fabricated or tested.

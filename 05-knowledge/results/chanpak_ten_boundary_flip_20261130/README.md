# The first three block widths rule out a ten-vertex boundary at the exponent-61 perfect number

**Answer.** No such boundary exists. Even the first **two** widths cannot agree on both sides of the same exterior arc reversal. No individual marked endpoint agrees through the first **three** widths. An independent divisibility argument explains why the required profile fails at the fourth width, even on larger boundaries. The target remains open on unrestricted tournaments.

Let $E_p=2^{p-1}(2^p-1)$. Contract the proposed transitive block to a marked vertex. Every outside vertex must beat all of the block or lose to all of it. The [inherited ten-boundary rigidity theorem](../artin_zeckendorf_aliquot_level11_20261130/GATE_WIDE.md) proves that even one integer hit at width $d$ for $E_{61}+e$, $e=\pm1$, would force
\[
                   F_s(w)=2s^2 4^w-s2^w+e
\]
at every positive width $w$, with $51\le d\le60$ and $s=2^{60-d}$. This establishes the direction needed to use small widths to decide the large target.

## The finite answer

The width-one contractions have eleven vertices. Among strong contractions, 450 exterior arc reversals produced the correct width-one pair. **Zero** retained both readings after the same mark was doubled. Of the 32 individual strong marked endpoints that passed widths one and two, **zero** passed width three. Singleton extensions account for every additional reducible candidate, and none supplies a joint width-two solution.

One near miss and its converse preserve both upper readings and the lower reading at width one. They cross $8127\leftrightarrow8129$ at width one. At width two the upper count is the required $32641$, while the lower is $31165$, short of $32639$ by $1474$. The full gain polynomial identifies exactly where the cancellation fails. The half-deficit $737=10^2+10\cdot13+3\cdot13^2$ is a level-11 norm. An actual arc correcting it is an additional requirement. [Joint enumeration, explicit tournament and commands](JOINT.md)

## Why more widths cannot repair the profile

The [cycle-packing formula for repeated visits](../chanpak_square25_dilation_20261123/EXTENSIONS.md) writes the ordinary path count on a single growing transitive block as
\[
 H(w)=\sum_{k\ge1} k!(k-1)! B_k {w\brace k},\qquad B_k\in\mathbb Z_{\ge0}.
\]
The Stirling number partitions the block vertices among $k$ nonempty visits. Their order adds $k!$ choices. The $k-1$ exterior return paths between successive visits can be permuted freely. Their orbits give the other factorial. This symmetry survives every orientation of the exterior.

Consequently
\[
     H(4)-6H(3)+11H(2)-6H(1)=144B_4 .
\]
For $F_s$ the same expression is $48s^2$, which is $48\bmod144$ for every power of two $s$. The fourth reading can never fit when the first three agree. Equivalently the profile would require exactly $s^2/3$ unordered configurations of three return paths. The denominator comes from the free order-three action inside the six orders of the paths.

| Extension | Consequence |
|---|---|
| Enclose every exponential coefficient using its factorial divisor and monochromatic runs. | Each $E_{61}$ neighbor separately needs **at least twelve exterior vertices** around every transitive homogeneous block. At twelve outside only two cut types and specified width ranges remain, and five vertex-disjoint return arcs are necessary. [Finite certificate](BOX.md) |
| Compare the largest exponential term with $2^{2p-1}$ by a lower bound on a linear form in logarithms. | For every fixed exterior budget $C\ge2$, the eventual closest ordinary path count is exactly $E_p+2^{p-1}+b_C$. The square-root gap persists even when the width is chosen independently for each exponent. [Proof and exact small-budget offsets](GAP.md) |
| Allow two independently growing transitive blocks. | Two binary growth factors can evade the single-block factorial. At strong quotient order ten none of the 545,026 distinct bilinear profiles hits either target even at independently chosen positive widths. The same exclusion holds through smaller strong orders. Faster growth can still give an isolated hit. [Guard theorem and two-port search](STRUCT.md) |
| Retain both factors of $u(2u-1)-1$. | No $u\ge2$ has both $u(2u-1)\pm1$ represented by $x^2+xy+3y^2$. On the seven-colour triangular torus, the 21 ambiguous edges give 14 cyclic faces and a degree-three cover on which the edge potential becomes single-valued. [Hecke norm, Pollock gaps, Hadwiger–Nelson, planar Jacobian and Hopf comparisons](LINKS.md) |

The global Chan–Pak question asks for ordinary path counts across *all* tournaments. An [existing strong lower witness](../chanpak_decimal_kernel_20261122/BACKCHAIN-LOWER.md) already attains $E_{61}-1$. The sharp remaining issue is a neighboring tournament at $E_{61}+1$ reached by one arc flip. The fixed-block exclusion gives a structural restriction on any such pair, including on the known lower endpoint. The four-site cut argument for the known gaps 7 and 21 also uses disjoint triangles, at a different scale. [Structural gap proof](../census_free_gaps_and_collatz_flags_20261130/README.md)

The [original conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf) and [Grinberg–Stanley's tournament cycle formula](https://arxiv.org/abs/2307.05569) give the background.

The numerical thresholds above are FINITE-EXACT with reproducible code. The all-width and asymptotic statements are PROVED with the dependencies identified in the linked notes.

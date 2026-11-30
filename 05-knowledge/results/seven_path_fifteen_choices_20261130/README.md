# Fifteen free arcs, and where seven and twenty-one still occur

A directed path on seven vertices prescribes **six** of the 21 arcs. The remaining $\binom72-6=\binom62=15$ are independent, giving 32,768 labelled fixed-path tilings. Prescribing that the path closes to a cycle fixes the seventh arc, leaving 14 independent choices and 16,384 closed tilings in the whole chart. In general the chart has $\binom{n-1}2$ free arcs. A class $T$ holds $H(T)/|\operatorname{Aut}(T)|$ tilings because its automorphisms act freely on the ordered Hamiltonian paths. For a non-self-converse class the unhalved merged node contains the tilings from both converse classes.

**PROVED, inherited.** Neither 7 nor 21 is an entire ordinary presentation fibre at any order. Neither can be an entire unhalved merged node: a self-converse node keeps its ordinary mass, and a pair doubles it. Exclusion as a raw Hamiltonian path count is a separate theorem. The unrestricted claim that every other positive odd integer is an ordinary path count remains **OPEN**. [THM-4812, presentation fibres](../../../01-canon/theorems/THM-4812-presentation-fibres-7-and-21-are-absent-at-every-order-orbit-product-lemma-vertex-transitive-lemma-closed-window.md) · [THM-1370, ordinary path counts](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) · [Chan and Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf)

## One board carrying $1,3,21,55$

On the natural path $1\to2\to\cdots\to7$, point every arc forward except
$$
                    5\to1,\qquad 7\to3,\qquad 7\to5 .
$$
This is a rigid tournament with three directed Hamilton cycles. Writing each from vertex one, they are $1234675$, $1246735$ and $1267345$. Their seven cuts each give **21 closed presentations**, and there are **34 open ones**. Thus on this board $1$ is the automorphism order, $3$ counts cycles, $21$ counts paths which close, and $55$ counts all presentations. The following breakdown by the subset of backward arcs used can also be checked by cutting a path at its descents: each intervening run must be increasing.

| Backward steps used | All paths | Of which close |
|---|---:|---:|
| None | 1 | 0 |
| $7\to5$ | 2 | 1 |
| $7\to3$ | 6 | 2 |
| $5\to1$ | 8 | 3 |
| $5\to1,\ 7\to5$ | 14 | 5 |
| $5\to1,\ 7\to3$ | 24 | 10 |
| Total | **55** | **21** |

There are four ordinary order-seven classes at height 55. They form two converse pairs. The pair shown above gives a merged node of mass **110**, with 42 closed presentations. The other pair has 14 closed and 41 open presentations per class. Exactly that second pair can reach each of 111, 167 and 169 by adjoining one vertex. Thus knowing which paths close distinguishes different extension behaviour at the same ordinary count. In the entire seven-site census, 35 ordinary classes have seven closed tilings and 27 have twenty-one. After merging converse pairs, exactly nine nodes contain seven closed tilings, and exactly three contain twenty-one. Those three nodes have total masses 27, 33 and 67. [Fibre classification, witnesses and prime-order residue theorem](FIBERS.md) · [Exact counts for the sparse board](port-witnesses.py) · [Earlier whole-source extension theorem](../chanpak_55_105_golden_20261110/targets/PROOF.md)

## Which measurements account for the numbers

* **Size and composition.** The four positive triangular Fibonacci numbers $1,3,21,55$ are the arc counts of tournaments on $2,3,7,11$ vertices. In the fixed-path chart, reversing nonconsecutive shortest chords gives $F_n$ distinct classes at order $n$. At size 7 they comprise 13 classes whose ordinary fibres contain 63 presentations in total. At size 8 they comprise **21 classes**, and at size 10 they comprise **55 classes**. At exactly sizes 4 and 8 this family cardinality equals the dimension of the ambient fixed-path cube. [Domino construction and all-order generating functions](TRIANGULAR.md) · [Luo Ming's triangular Fibonacci theorem](https://fq.math.ca/Scanned/27-2/ming.pdf)
* **Physical moves.** In the order-five chart the two nine-view classes supply 5 and 16 physical flips to 11, respectively. Embedding their cores as consecutive intervals gives exactly $21(n-4)$ such edges at every $n\ge5$. At seven this gives **63** edges of the 15-dimensional cube. A different obstruction occurs at 55: no single reversal anywhere connects it to 53 or 57, though all three heights are attained. Its nearest one-flip neighbours downward and upward are 49 and 59. [Proof and route enumeration](GEOMETRY.md)
* **Prime-order symmetry.** The residue of the number of closed presentations modulo a prime order detects vertex-transitivity. A nonzero residue determines the order of the automorphism group. The first prime order whose residue menu contains both 7 and 21 is **43**, and the first admitting all of $1,3,21,55$ is **2311**. These are residues of closed presentations. Compare the independent role of 21 and 55 as group orders of the Paley tournaments on seven and eleven vertices. [Residue formula and multiplicities](FIBERS.md) · [Paley arc flags and decomposition of the fifteen bits](../seven_vertex_tiling_gaps_paley_flags_20261130/README.md)

## A gain of two which keeps the same closing paths

**PROVED.** At every odd order $n=2p+1\ge7$, a pair of rigid tournaments share their unique Hamilton cycle and differ by one arc whose reversal adds two ordinary Hamilton paths. Their $n$ closing presentations therefore come from cuts of the very same cycle. At seven vertices this gives a $25\to27$ flip with seven closed paths on each side. At order 21 both sides have 21 closed paths. Starting specifically from the seven-site $55=21+34$ source above, one allowed block doubling and an ordinary arc flip give $137\to139$ with all 24 closing paths unchanged.

For the exponent-61 target the odd-order construction gives a gain-two flip on 123 vertices with midpoint $E_{61}-2^{59}$. The residual error is **exactly optimal** over all ordinary cores on at most six vertices with the stated two blocks of arbitrary positive widths and a physical flip inside the ordinary core. In this family the same error law $-2^{p-2}$ is eventually optimal across exponents. The exact crossing at $E_{61}$ remains open. [Construction, proof of optimality and reproduction](PORTS.md)

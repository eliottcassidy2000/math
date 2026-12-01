# Source, sink, and the Fano signature of a sevenfold extension

**December 1, 2026.** Exact identities and a finite Fano census. Continuing the [two-contact construction](../chanpak_two_contacts_moore_six_digit_shell_20261201/README.md), the [prior Fano wiring](../session321_selective_returns_and_fano_wiring_20261113/FANO_METAGRAPH.md), and the [divisor defect conventions](../supersingular_divisor_shapes_qseries_20261022.md). None of these shows that every prime admits a sevenfold extension.

## 1. A source and sink are neutral, until their mutual arc is reversed

For any nonempty tournament $T$, write $H$ for the number of Hamiltonian paths and $F_k$ for the number of ordered covers by $k$ directed path slots, allowing empty slots. Thus $F_1=H$. Add $s\to T\to t$ and $s\to t$. Every spanning path starts at the source $s$ and ends at the sink $t$. Path covers, on the other hand, may place the two boundary vertices in any two slots, independently. Consequently
$$H_{\text{open}}=H,\qquad (F_k)_{\text{open}}=k^2 F_k.$$

Now reverse just the mutual arc, to $t\to s$. The labels mark the original endpoints, not a genuine source or sink after the reversal. A Hamiltonian path that does not use $t\to s$ still has unique first and last vertices. A path that uses it has form
$$ P_1\ \to t\to s\to\ P_2,$$
where each $P_i$ may be empty, and every ordered two-slot cover gives exactly one such path. Thus
$$H_{\text{feedback}}=H+F_2.$$
More generally $(F_k)_{\text{feedback}}=k(kF_k-F_{k-1}+F_{k+1})$: if the boundary vertices are in different slots they are endpoint caps, and if they occupy the same slot, either there is a nonempty segment between $s$ and $t$, or that slot has two segments around the feedback seam. This is an endpoint calculation, independent of any geometric interpretation.

**This one seam cannot multiply by 7**, even if transitive boundary padding is added before closing it. If there are $\ell$ neutral padding sites inside the end caps, the change is $2^\ell F_2$. The ratio $F_2/H\ge |T|+1$ because cutting each spanning path at an interior gap gives a distinct ordered two-path cover; the two endpoint cuts give the two one-path slots. So without padding, to have $F_2=6H$ one need only check orders at most five. The exact fixed-path census eliminates them. With one padding site a ratio of 3 is required; orders one and two have ratios 2 and 4, and higher ones have ratio at least 4. With more padding even the bound 2 is enough to rule it out. By contrast, the two nonuniform contacts found in the earlier session preserve a whole *decorated* tournament and send
$$H+6F_2\longmapsto 7(H+6F_2).$$
They are not a genuine source and sink.

## 2. The Fano line orientations give an exact seven-adic signature

Put the Fano points at $\mathbb Z/7$, with line $L_j=j+\{1,2,4\}$. The Fano property follows because the six ordered nonzero differences in $\{1,2,4\}$ are all distinct. On each line start with the directed order $j+1\to j+2\to j+4\to j+1$, and allow it to be reversed independently. Every pair is on exactly one line, so each seven-bit mask gives a tournament. In this chart every vertex has three in- and three out-neighbors, so there is no genuine source or sink inside the seven sites.

The high-count masks are exactly the binary Hamming code of the **dual** Fano plane: the span of the seven three-line stars through a point, with weights $0,3,4,7$ occurring $1,7,7,1$ times. The replay enumerates all 128 masks and verifies both cycle profiles below. Its second check acts on masks by the 168 Fano automorphisms and by global converse; each of the high and low strata is a single orbit under that extended action.

| Fano line-reversal mask | Number | $(C_3,C_5,C_7,\text{disjoint triangle pairs})$ | $H$ | $F_2$ |
|---|---:|---|---:|---:|
| Hamming code | 16 | $(14,42,24,7)$ | 189 | 2016 |
| Outside the code | 112 | $(14,36,15,10)$ | 171 | 1980 |

An independent count check comes from the [odd-cycle packing formula](https://arxiv.org/abs/2307.05569). At order seven a pack can have only a single odd cycle, or a disjoint triangle pair, or be empty. A pack with $j$ cycles occupying $d$ vertices contributes $2^j$ to $H$ and $2^j 2^{7-d+j}$ to $F_2$, because each individual cycle must be monochromatic in a two-slot cover. The profiles above therefore determine both columns. The zero mask is the cyclic Paley orientation: translation acts freely on the paths, explaining its divisibility by seven without computing 189.

In a typed sense there are **two** factors of seven here:
* The code has eight cosets: one zero syndrome and seven nonzero syndromes, each with 16 masks. This is a ratio of orientation masks, not of paths in one tournament. Equivalently the syndrome space is $\mathbb F_2^3$ and its nonzero labels form a Fano plane.
* Use an actual Fano tournament from the table as the payload of the two-contact extension. The high row gives $12285\to85995$; the low row gives $12051\to84357$. The lower count has $v_7=1$ exactly on the Hamming code and $v_7=0$ off it; adjoining the two contacts raises each valuation by one. In particular the **upper** tournament has count divisible by $49$ exactly on the zero-syndrome stratum.

Neutral source/sink caps can change this detector without changing $H$: on the low row $H+24F_2=47691$ is divisible by 7, whereas $H+6F_2=12051$ is not. Thus ordinary path count and boundary response really are different observables.

## 3. The repeated prime: an actual witness and the divisor lattice's two projections

For $U$ a transitive chain of six sites, $(H,F_2)=(1,64)$. The very same two-contact construction gives a ten-vertex tournament of count $385$ as an induced subtournament of a twelve-vertex tournament of count $2695$:
$$385=5\cdot7\cdot11\quad\longmapsto\quad2695=7^2\cdot5\cdot11.$$
This is a literal $pqr\to p^2qr$ example with $p=7$, not an analogy obtained by noticing just a factor of 7. The replay calculates both counts directly. The Fano high row has a related factorization $12285=3^3\cdot5\cdot7\cdot13$ and its extension raises just the 7-exponent. That row is *not* of the bare $p^2qr$ form because of the extra factor $3^3$.

For general distinct primes $p,q,r$, the divisibility poset of $p^2qr$ is $[0,2]\times[0,1]^2$. Its bottom and top are 1 and $p^2qr$, the source and sink of its upwards Hasse diagram. They are not tournament vertices under this comparison. Delete both, leaving ten interior divisors.
 
* **Support projection** forgets the magnitude of the exponents: the seven nonempty supports give Fano labels. Three have an extra preimage from the $p^2$ layer, at $p,pq,pr$. The three prime atoms $p,q,r$ map to those three sites by the linear shear $(a,b,c)\mapsto(a+b+c,b,c)$ over $\mathbb F_2$. Lifting to the extra preimage gives the explicit bijection $p\mapsto p^2,\ q\mapsto p^2q,\ r\mapsto p^2r$. So the older count $F=S+U$ (ten interior divisors = seven squarefree + three primes) has a matching of the three excess fibres to the three prime atoms. For $p^a q_1\cdots q_k$ with $a\ge2$, the excess has size $(a-1)2^k-1$; equality with $k+1$ atoms yields $p^3$ and $p^2qr$ in this one-repeated-prime family. For $a=2$ the dimension-three Fano shadow is exactly where the equality occurs.
* **Square-class projection** instead reads exponents mod 2. Unlike support, it makes multiplication addition in the binary three-dimensional space. The top has label $qr$, not $pqr$. Complementing a divisor $d\mapsto p^2qr/d$ therefore translates its label by $qr$. The three Fano lines through $qr$ pair $q\leftrightarrow r$, $p\leftrightarrow pqr$, and $pq\leftrightarrow pr$ on labels; the extended affine pair $0\leftrightarrow qr$ contains the endpoint shadows. On the ten interior divisors the pair multiplicities are respectively $2,1,1,1$, totaling five pairs. For example $p^2$ survives at square-class zero and pairs with $qr$, while the removed pair was $1$ and $p^2qr$. Multiplying the count $385$ by 7 toggles its $p$ square-class coordinate, from $pqr$ to $qr$, but retains the full three-prime support.

The distinction is the useful one: actual source/sink padding fixes $H$ and modifies the next readout; the Fano code separates two responses; exponent parity retains a direction for multiplication but loses the extra divisor fibres. None of the three maps by itself is a selector for arbitrary counts.

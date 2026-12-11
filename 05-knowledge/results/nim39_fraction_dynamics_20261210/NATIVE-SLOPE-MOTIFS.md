# Repeated native sections force a plane-energy slope above 3.403

Let $Q$ be the ordinary accelerated Collatz parity code. Write $E_h=2^hp_h$ for its normalized energy of ordered losing planes, including degeneracies. For each $k$ and every exact native section class $C=(g,t)$ let $n_C$ be its number of low raw prefixes of length $k$: they have odd count $g$ and canonical endpoint $t$. Repeated sections and ordinary neighbor coalescence give the following unconditional bounds.
$$
 E_h\ge 3h-O(1),\qquad
 \liminf_{h\to\infty}\frac{E_h}{h}
  \ \ge\ 3\left(1+\sum_{k\ge1}4^{-k}\sum_{C\text{ at }k}n_C(n_C-1)\right)
  \ >\ 3.40326 .
$$
**PROVED**, with the last decimal using only $k\le17$. The iterated version below strengthens these coefficients to $3.40473529\ldots$ for total energy and $1.20020983\ldots$ for odd directions. The earlier $3h/2$ universal dyadic bound and the native bound above $2.100h$ did not track multiplicity of the arithmetic sections. Here the positive correction counts disjoint occurrences of four-corner motifs with one prescribed highest direction valuation. The numerical prediction $11/3$ remains open. [Native energy and the highest-direction identity](RANDOM-TREE.md) · [Native affine classes](EDIT-CLASS-SIZE.md)

## The highest direction and its diagonal

Fix $h$, let $N=2^h$, and view nonzero XOR differences as binary directions. For $0\le k<h$, let $A_{h,k}$ be $N^{-2}$ times the number of triples $(d,x,y)$ passing the derivative collision test with $v_2(d)=k$ and $x\not\equiv y\pmod{2^k}$. Every such plane is nondegenerate, and $d$ is its unique direction of largest valuation: the other directions $x\oplus y$ and $x\oplus y\oplus d$ have equal valuation below $k$. Conversely each such plane gives eight of these triples, against 24 triples in the unrestricted nondegenerate count. Thus
$$
                  E_h=3-2/N+3\sum_{k<h} A_{h,k}.
$$
This is the $(T_k-W_k)/N^2$ decomposition of the earlier energy note.

Write $F_a(z)=Q(3^{g(a)}z+t(a))$ for the high section at low raw prefix $a<2^k$. For an arbitrary dyadic section $F$, let $B_m^{\rm odd}(F)$ be its derivative matrix restricted to odd input and odd output masks modulo $2^m$. It is doubly stochastic since $F$ preserves opposite parity and the unrestricted derivative matrix is doubly stochastic. Even a section interchanging the parity classes preserves their opposite-parity relation. Write $O_m(F)=\|B_m^{\rm odd}(F)\|_{\rm F}^2$. Conditioning on the two low prefixes gives the exact identity
$$
       A_{h,k}=4^{-k}\sum_{a\ne b}
          \langle B_{h-k}^{\rm odd}(F_a),B_{h-k}^{\rm odd}(F_b)\rangle_{\rm F}.
$$
In fact $d=2^k u$ with $u$ odd, and each raw pair with difference $d$ stays inside its own low prefix. The possible high output differences and their collision are exactly those of the two displayed odd derivative matrices. Every term is nonnegative.

Choose fixed $p$ with $1/2<p<1/\log_2 3$ and then $\eta>0$ with $\eta+p\log_2 3<1$. Keep only prefixes in classes of size at least $M_k=2^{\eta k}$. Their share $m_k$ is $1-O(e^{-c k})$. Indeed $g>pk$ has exponentially small Bernoulli upper tail. At any remaining weight there are at most $3^g$ endpoints, so the small classes account in total for at most $(k+1)3^{pk}M_k/2^k$ of all prefixes.

Include the diagonal temporarily. The retained full double sum divided by $4^k$ equals $\|2^{-k}\sum_{a\text{ kept}}B_{h-k}^{\rm odd}(F_a)\|_{\rm F}^2\ge m_k^2$. This follows from fixed row sums $m_k$ and a square matrix, by Cauchy–Schwarz in each row. In a retained class the $n_C^2$ ordered pairs have identical summands, and only $n_C$ are diagonal. Thus the retained diagonal is at most $1/M_k$ times the retained full sum, even if some individual section energies are extremely large. Consequently
$$
                    A_{h,k}\ge(1-1/M_k)m_k^2\ge1-O(e^{-c'k})
$$
uniformly over the remaining width $h-k$. Summing proves the first bound. The crucial point is a relative bound on the diagonal; an absolute estimate on each section would lose a positive fraction of the levels.

## The odd-direction slope of every fixed native section

**PROVED.** For any fixed $F(z)=Q(3^jz+b)$ with nonnegative integer $j$ and integer $b$, 
$$
                        O_h(F)\ \ge\ h-O_F(\sqrt h).
$$
In particular the native odd-direction energy has at least its full random-tree leading slope one. At each $k\ge1$ pair the low even addresses $a$ with their odd neighbors $a+1$. Their resulting high sections of $F$ coincide for a fraction $m_{F,k}=1-O_F(k^{-1/2})$ of the pairs. Indeed conditioned on even raw input, the two starting arithmetic addresses $3^jX+b$ and $3^j(X+1)+b$ differ by a fixed integer and the first has Haar law conditioned on one parity. The probability that their affine relation has not reached identity by $k$ is at most twice the unconditioned $O_F(k^{-1/2})$ bound. Upon affine absorption the odd counts and actual Terras endpoints agree. This event depends on the first $k$ raw bits; the arithmetic endpoint transforms on the remaining common raw tail are then identical. [Sharp affine merge-time theorem](AFFINE-MERGE-TIME.md)

Restrict the preceding highest-direction count at level $k$ to ordered low pairs $(a,b)$ of opposite parity drawn from the matched even and odd sets. The list of sections in the retained even set is exactly the same as in the retained odd set under the neighbor matching. Both orientations together therefore contribute at least
$$
          2\left\|2^{-k}\sum_{a\text{ retained even}}B^{\rm odd}_{h-k}(F_a)\right\|_{\rm F}^2
                         \ \ge\ m_{F,k}^2/2
$$
to that normalized highest-direction count. Here $F_a$ denotes the section of this chosen $F$. Every plane being counted has two odd directions and one higher direction; its triples in $O_h(F)$ have multiplicity sixteen versus eight in this highest-direction sum. Distinct $k$ remain disjoint. Sum twice the bound over $1\le k<h$, discarding degeneracies, to get the claimed result. This proof uses native arithmetic coalescence as well as the dyadic plane symmetry.

## A summable series of physical motifs

Fix $K$ while $h\to\infty$. For $1\le k\le K$, all $n_C(n_C-1)$ ordered distinct low pairs from one section class contribute the same $O_{h-k}(F_C)$ to the exact double sum. The odd-direction theorem lower bounds each by $h-k-O_{F_C}(\sqrt h)$. The number of sections here is finite. At the remaining $k>K$ use the uniform bound $A_{h,k}\ge1-O(e^{-c' k})$. Dividing the full energy by $h$, taking the lower limit, and then increasing $K$ proves the series lower bound. Its summands are summable: the class-mass estimate $2^{-k}\sum_C n_C^2\le(4/3)^k$ bounds the $k$ summand before the outer factor 3 by $(2/3)^k$. [Class-mass estimate](EDIT-MASS.md)

The ordered multiplicities can be counted without enumerating any planes. From $(g,t)$ append an even or odd parity bit to obtain respectively $(g,t/2\bmod3^g)$ and $(g+1,(3t+1)/2\bmod3^{g+1})$. Select the canonical representatives in each case. Accumulating multiplicities and summing $n_C(n_C-1)$ gives a cumulative lower coefficient $3.1875$ by $k=4$, $3.39061546\ldots$ by $k=10$, and $3.40326663\ldots$ by $k=17$. [Exact rational replay](native_slope_motifs.py)

## Odd-direction excess and iterated motifs

Write $L(F)=\liminf_h O_h(F)/h$. For a section $F=Q(3^jz+b)$, write $n_{C,0}$ and $n_{C,1}$ for the numbers of even and odd low raw prefixes whose high section is $C$ at the indicated width. Then
$$
 L(F)\ \ge\ 1+\sum_{k\ge1}4^{1-k}\sum_{C\text{ at }k}
                       n_{C,0}n_{C,1} L(C).
$$
**PROVED.** At fixed $k$, ordered opposite-parity pairs with identical section contribute $2n_{C,0}n_{C,1}O_{h-k}(C)/4^k$ to the restricted highest-direction count. The two odd orientations give the additional factor two. At $k>K$ retain the matched-neighbor baseline from the preceding proof. Divide by $h$, take the lower limit for the finite set of levels $k\le K$, and then take $K$ to infinity. The same finite-level argument in the total energy gives
$$
 \liminf_h E_h/h\ \ge\ 3+3\sum_{k\ge1}4^{-k}
                 \sum_{C\text{ at }k}n_C(n_C-1)L(C).
$$
All terms are nonnegative. Thus any truncation of the displayed substitutions, initialized at the proved value $L(C)\ge1$, gives a certificate. The two raw successors of $(j,b)$ are computed from $x=b+3^je$, $e\in\{0,1\}$, as $(j+(x\bmod2),T(x))$. This keeps the parity of the first raw bit and counts repeated sections at every deeper width. The replay truncates by the sum of widths along each successive substitution.

| Total allowed width | Total slope, first substitution | Odd slope, first substitution | Total slope, iterated | Odd slope, iterated |
|---:|---:|---:|---:|---:|
| 4 | 3.18750000 | 1.10937500 | 3.18750000 | 1.10937500 |
| 10 | 3.39061546 | 1.19524765 | 3.39089012 | 1.19541550 |
| 17 | 3.40326664 | 1.19952192 | 3.40442633 | 1.20010874 |
| 19 | 3.40352914 | 1.19960382 | 3.40473530 | 1.20020983 |

**FINITE-EXACT.** The final row gives unconditional iterated lower coefficients
$233971627923/68719476736$ for all directions and $20619447941/17179869184$ for odd directions. The Haar-tree odd stratum has mean $h$ at width $h$, so the ordinary native odd-direction excess grows at least linearly with lower coefficient greater than $0.20020$. This bound uses the accumulated energy. Reproduce with `python3 05-knowledge/results/nim39_fraction_dynamics_20261210/native_slope_motifs.py`. [Valuation benchmark](RANDOM-TREE.md)

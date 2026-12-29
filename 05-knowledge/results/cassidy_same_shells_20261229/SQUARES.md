# The entire 160th moment away from square products

**PROVED reduction for the actual disk.** At each scale use the same $r_2$ in 80 Fourier factors and 80 weighted physical counts. In the joint expansion one can discard **every tuple for which any nonempty subset of the 160 squared norms has square product**. This includes relations mixing both lists. One can simultaneously require separation by $M^{79/160}$ within each list. The remaining signed sum has the same $R^{1+2\delta}$ test as the untrimmed moment. Its required upper bound is **OPEN**.

This takes the [concurrent deletion of exceptional pairs](../../../research/torus-hardy-pairs.md) in a different direction. Here the exclusions can involve all slots at once. The moment concerns single frequency scales integrated over the full radius interval. The comparison uses neither a conjectural independence law nor a replacement of the counts by random coefficients.

## Two descriptions, one expansion

Let $p=2q\ge4$, with $p=160$ the main case. Use $S_M,w,Y_p$ of [the band estimate](BANDS.md). For $R/2\le t\le3R$, write
$$
 a_m(t)=\phi(m/M)r_2(m)m^{-3/4} e(t\sqrt m),\qquad
 b_n(t)=r_2(n)\widehat f_t(\sqrt n,0)\ \mathbf 1_{R/4\le\sqrt n\le4R},
$$
where $f_t(x)=\phi(|x|^2/M)|x|^{-3/2}e(t|x|)$, zero at zero. Put $S=\sum a_m$ and $U=\sum b_n$. By [radial Poisson summation](ERASURES.md#physical-readings) with these comparable intervals,
$$
 U=S+O_A(R^{-A}),\qquad
 |b_n|\ll_{B,\epsilon} R^{-1/2+\epsilon}
           (1+\sqrt M|\sqrt n-t|)^{-B}.                             \tag{1}
$$
Indeed $M^{1/4}(R\sqrt M)^{-1/2}=R^{-1/2}$. For any desired $B$ take the Bessel remainder sufficiently far. The omitted ranges have a gap of order $R$ from $t$ and cost an arbitrary negative power as there.

Expand $S^q\overline U^{\,q}$ in ordered slots. Define $Z_M(t)$ to be the sum of the original complex summands satisfying both conditions below.

1. The classes of all $p$ labels in $\mathbb Q_{>0}^{\times}/(\mathbb Q_{>0}^{\times})^2$ are linearly independent over $\mathbb F_2$.
2. Inside either list no two labels are related by a chosen symmetric forbidden relation of maximum degree $O(M^{1/2-1/p})$. For instance discard pairs of integers at distance at most $M^{1/2-1/p}$. The relation can vary measurably with $t$ and the band, but is fixed before summing the tuples.

For real $w$ as in the band estimate, put
$$
     Z_p(R)=\sum_{M\le R}\sqrt M\int w(t/R)\Re Z_M(t)\,dt
$$
over dyadic $M$. No absolute values are taken over tuples. For every $\epsilon>0$,
$$
 \boxed{\displaystyle
   |Y_p(R)-Z_p(R)|\ll_{p,\epsilon}
   \sum_{j=1}^p R^{j/p+\epsilon}Y_p(R)^{1-j/p}.}                      \tag{2}
$$
In particular the upper bound $Z_p(R)\ll_p R^{1+2\delta}$ is equivalent to the original budget. Indeed use Young's inequality with a small constant on $Y_p$ to absorb the first $p-1$ terms, taking $\epsilon$ sufficiently small. When the original moment exceeds $R^{1+\eta}$ for any fixed $\eta>0$, the relative error tends to zero. The argument applies also to any subcollection of bands.

## The cost of prescribing one square class

Let $d(n)$ be the squarefree kernel, so $n=d(n)j^2$. For either weight list $c=a,b$ put $F_c(d)=\sum_{d(n)=d}|c_n|$. Uniformly,
$$
                       \|F_c\|_2\ll_\epsilon M^{-1/4}R^\epsilon .     \tag{3}
$$
For $a$, each class costs at most $O_\epsilon(M^{-1/4}d^{-1/2}R^\epsilon)$ by counting $j$ and using the divisor bound. Sum squares for $d\le2M$. For $b$, the radii in one class have spacing $\sqrt d\ge1$, so (1) gives $\max F_b\ll R^{-1/2+\epsilon}$. The total mass is $O_\epsilon(R^{1/2+\epsilon}/\sqrt M)$ since each radius interval of length $1/\sqrt M$ meets $O(R/\sqrt M)$ integer squared radii. Multiplying proves (3).

Take $j$ slots of either kind, in any combination. For any fixed squarefree $D\le R^{O_p(1)}$ the absolute mass with
$d(n_1\cdots n_j)=D$ satisfies
$$
        \sum_{d(n_1\cdots n_j)=D}\prod_i |c^{(i)}_{n_i}|
                     \ll_{p,\epsilon} R^\epsilon M^{-j/4}.           \tag{4}
$$

To prove this, group by $d_i=d(n_i)$. At each prime dividing $D$ choose one of the slots carrying that prime in $d_i$ and set aside this occurrence. The products $u_i$ set aside at the slots have product $D$ and there are at most $\tau(D)^j=R^{o(1)}$ choices. Pair the remaining occurrences of each prime, which are even in number. The two ends are distinct since $d_i$ is squarefree. This gives positive edge labels $v_{ik}=v_{ki}$ with
$$
                           d_i=u_i\prod_{k\ne i}v_{ik}.
$$
For fixed $u_i$ allow all edge labels, assigning zero when the displayed product is outside the support of $F_{c^{(i)}}$. This can only overcount. Each edge variable is shared by exactly two factors. Cauchy–Schwarz in that variable replaces these two factors by their separate square norms in it. Iterate until no edges remain. The result is bounded by the product of the vertex $\ell^2$ norms over all incident variables. At a vertex a given $d_i$ occurs at most $\tau(d_i)^j=R^{o(1)}$ times, so (3) proves (4). This also covers one slot by its supremum bound.

## Overlaps of the restrictions

Use inclusion-exclusion over the finitely many bad events, with constants allowed to depend on $p$. The following argument controls every nonempty intersection. It avoids summing all $p$ slots absolutely when only a few are involved.

First impose the selected square-product events. Order the subsets arbitrarily. At a new subset, with the previously encountered labels fixed, the product of its **new** labels has prescribed square class. Charge $M^{-1/4}$ per new slot by (4) up to arbitrarily small powers of $R$. When there are no new slots, simply use the indicator bound one. These successive bounds are uniform in the old labels, so one can perform the sums from the last new group back to the first.

Next attach slots linked by the selected forbidden pairs. Put $D_0=M^{1/2-1/p}$. Each added slot attached to a known one costs, up to arbitrarily small power losses,
$$
             O(D_0 M^{-3/4})\quad\text{or}\quad O(D_0 R^{-1/2})
                        \ll M^{-1/p}
$$
according to its list. For a connected component with no previous slot, start with one edge. Its two slots cost together at most
$$
    O(D_0 M^{1/4}M^{-3/4})\quad\text{or}\quad
    O(D_0 R^{1/2}M^{-1/2}R^{-1/2})=O(M^{-1/p}).
$$
Use a spanning tree and ignore the remaining restrictions in that component. This is where keeping the two forbidden-pair relations within their respective lists matters.

Thus $j$ involved slots cost at most $R^\epsilon M^{-j/(2p)}$. The untouched slots still sum with their signs to factors of $S$ or $\overline U$. By (1),
$$
 \left||S|^p-Z_M(t)\right|
      \ll_{p,\epsilon} R^\epsilon \sum_{j=1}^p
                 M^{-j/(2p)} |S|^{p-j}+O_A(R^{-A}).
$$
Without the optional forbidden pairs one can use $M^{-j/4}$ instead. Finally use Hölder on the disjoint union of the weighted bands. The $p$th power integral of $M^{-1/(2p)}$ against $\sqrt M w(t/R)\,dt$ summed over them is $O(R\log(2R))$. This proves (2).

## What remains after the deletion

For the all-spectral expansion $S^q\overline S^{\,q}$ the same proof works unchanged. There are then **no exact zero phases** among the retained tuples, since distinct squarefree radicals are linearly independent over $\mathbb Q$. The smooth Fourier weight still sees very small nonzero signed sums of square roots. For the mixed expansion, (1) localizes the physical labels to the very radius where these phases are being tested. Even after deleting all square dependencies, the remaining signed excess could in principle be large. Bounding that excess in the middle range of [the endpoint result](BANDS.md#more-of-the-160th-moment-is-controlled) is the unsolved step.

# Two Pollock axes: a residue theorem, a logarithmic selector cost, and a positive-size barrier

**Status:** proved for the paired ansatz, not the tetrahedral or octahedral Pollock conjecture. The [archived odd-Moore axis calculation](https://github.com/eliottcassidy2000/math/blob/05d03d909b4dfc75c271d3d8a716c8f0c8274494/research/sixty-modular-cutoff-and-odd-moore-pollock-axes.md) shows why two identical axes lose residues. The [atlas's wedge/frieze gcd register](https://github.com/eliottcassidy2000/abstract-structures/blob/458f52ea27d27f6e8371b9407309e825eaf98dbf/abstract-concepts/wedge-frieze-cycle-return-gcd-certification.md) suggests tracking which axes vanish at each prime, not just their size. The [Petersen ternary construction](https://github.com/eliottcassidy2000/math/blob/main/research/petersen_physical_cycles_pollock_ternary_and_rule90_loss_20261213.md) supplies a separate warning: freedom in residues need not fill a bounded positive shell.

## 1. Exactly which moduli do two axes cover?

Write F(x)=(x³−x)/6 and O(x)=(2x³+x)/3. The tetrahedral sequence is F(n+1), n≥0. For a positive odd A, the two centered F indices (A−1)/2−t and (A+1)/2+t give
```
F((A−1)/2−t)+F((A+1)/2+t) = C_A + A t(t+1)/2,
C_A = F((A−1)/2)+F((A+1)/2).
O(m−t)+O(m+t) = 2O(m)+4m t².
```
Use two such pairs and one free selector H(x), with H=F or O respectively. In each lane let C be the sum of the pair baselines and let A,B denote the two coefficients (so in the octahedral lane A=4m and B=4n). For a modulus M and target N, allowing arbitrary integer indices, the necessary and sufficient conditions are
```
N−C ∈ H(F_p) for every p≥5 dividing gcd(A,B,M).
```
In particular a coprime choice of odd centers such as 5 and 7 (or octahedral m=5, n=7) clears the obstruction for every modulus; the same axis 5 twice does not.

**Proof.** At p≥5 both selector cubics, after output scaling, are x³+ux with u≠0. Their image size is (2p+χ_p(−3))/3, and every image value has a simple preimage. To count, the conic a²+ab+b²=−u has p−χ_p(−3) points by the quadratic norm count. If there are c critical points, exactly c image fibers have two distinct roots (one double and one simple), and the off-diagonal collisions total p−χ_p(−3)−c. The remaining off-diagonal collisions occur in groups of six at three-root fibers. A fiber cannot be all critical, since a triple root of this cubic would force u=0.

If at least one pair coefficient is nonzero mod p, hold the other pair at its baseline. The surviving quadratic takes (p+1)/2 values. That image size and the selector image size sum to more than p, so every target is attainable. If both coefficients vanish, exactly the displayed selector condition remains. In either case the selector has a simple preimage, and Hensel lifting works with both pair offsets fixed. At p=2, F(2u)=u(4u²−1)/3 and O(u) have a simple preimage of each residue mod 2. At p=3, F(3u)=u(9u²−1)/2 and O(3u)=u(18u²+1) do the same. Thus at 2 and 3 the selector alone suffices, with the offsets fixed. Combine prime-power choices by CRT on the three variables, increasing each input precision by the local valuation of the relevant polynomial denominator if necessary. This CRT does not preserve positivity of both members of either fixed-center pair.

## 2. If only one axis survives, the selector cannot come from a bounded menu

At a prime p≥5 dividing exactly one coefficient, complete the square in the surviving variable. After a fixed translation, the target set for a selector value h is h+aQ, where Q is the set of squares including zero and a≠0. A menu is a subset of H(F_p); for each h in the menu, allow its selected simple branch to lift to any precision. Such a menu covers every prime-power target iff the translates h+aQ cover F_p.

Let b_p(a,H) be the least menu size. Uniformly in a and in the two selector families,
```
(1/2−o(1)) log₂ p ≤ b_p(a,H) ≤ (1+o(1)) log₂ p.
```
For the lower bound, any r distinct h leave at least p/2^r−r√p/2−r targets uncovered. Away from the h themselves use the indicator product 2^(−r) ∏_h(1−χ((y−h)/a)), expand, and apply the squarefree [quadratic-character Weil bound](https://fanchung.ucsd.edu/wp/sum.pdf) to each nonempty subset. The sum of its degree bounds is at most r·2^(r−1); discarding the zero sites costs at most r. For the upper bound, a uniform random x has probability at most 1/2+1/√p of missing any fixed target, by the same Weil bound for the cubic χ((y−H(x))/a). It is not a square, even when it has a repeated root, since its degree is odd. Averaging lets one greedily pick the next menu member so that the number of uncovered targets decreases by at least that factor. This gives a deterministic logarithmic bound.

When p≡1 mod 4 this is precisely a restricted dominating set of the Paley graph or its complement, with allowed centers in H(F_p); when p≡3 mod 4 it is the analogous closed out-neighborhood cover of the Paley tournament or its reverse. At p=5 both graph choices are C₅, and two centers suffice in either lane: normalized a=1 uses {1,4}; a=2 uses {0,1}. Both selector images are {0,1,4}. For comparison the degree-three Petersen Moore graph takes three closed neighborhoods: two cover at most eight vertices, and in its outer/inner pentagon labeling the vertices u₀,u₂,v₁ cover all ten (v_i has neighbors v_(i±2) and u_i). This is a graph-cover comparison, not an arithmetic identification of Petersen with a second surviving coefficient. The two fivefold orbits cannot restore a coefficient that vanished mod 5.

## 3. An unconditional positive height fence

Allow the two chosen axes to vary with each target, but keep all their centers at most Y and require positive indices. The four paired summands then contribute at most O(Y³), since every member of each pair is at most twice its center (up to a constant shift). A represented N≤X lies in one of O(X^(1/3)) intervals of length O(1+Y³), each beginning at the value of the fifth figurate number. Thus the number of represented targets is O(X^(1/3)(1+Y³)). It is o(X) if Y=o(X^(2/9)). The same bound holds with three bounded-center pairs and one octahedral selector, the seven-term form. This remains true with arbitrary target-dependent coprime axes and is a genuine obstruction to using a bounded Moore gadget with only its selector growing. It is not an obstruction to unpaired Pollock representations. The next question is whether growing independent axes can fill a positive shell at the critical scale, not whether another finite residue wheel clears.

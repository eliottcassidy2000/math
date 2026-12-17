# Allowing smaller CRT guards removes the linear guard cost

The [large-guard frontier for the high-modulus five-gram collision](https://github.com/eliottcassidy2000/abstract-structures/blob/90078eca8ce4fea51d364dbfc26a3054ccae2bd9/research/gilbreath-high-modulus-disjoint-hull-guard-frontier.md) has a linear bulk term because it requires every added prime to exceed the hull. The *same shortest hull* \(H=4M+1242\), and *any fixed legal phase* through 31, admit a full guard certificate using
\[
 O(H/\log H)=O(M/\log M)
\]
additional distinct primes, with largest guard \(O(H)\). Conversely every full guard certificate for this placement, even allowing arbitrary smaller primes, costs \(\Omega(\sqrt M/\log M)\). Neither bound asserts primality at the required sites.

## A general fixed-tuple upper bound

Let \(A\subset[0,H]\) be the required offsets and \(|A|\le K\), with \(K\) fixed. Assume a fixed base wheel assigns a legal residue at every prime up to at least \(K-1\), as in the five-gram example with 32 required offsets and base wheel through 31. For every unused prime \(p\le Y=\lfloor\sqrt H\rfloor\), independently choose a uniform start residue avoiding the negatives of every required offset. At each \(p>K\) this is possible. For an unwanted offset \(x\notin A\), if it does not collide with a required offset mod \(p\), its probability of surviving the guard is at most \(1-1/p\). (At the finitely many remaining small primes choose legal residues separately.) Thus its survival probability is at most
\[
 \frac{O_K(1)}{\log Y}\prod_{a\in A}
 \frac{|x-a|}{\varphi(|x-a|)}.
\]
The constant may also depend on the fixed base wheel. To see the estimate, restore the missing small-prime factors to \(\prod_{p\le Y}(1-1/p)\) and pay their reciprocals only at primes dividing some \(x-a\). The finite Euler product inverse dominates \(\sum_{n\le Y}1/n\), which suffices here.

The arithmetic weight has bounded average uniformly in the required offsets. Indeed for \(g(u)=u/\varphi(u)\), write \(g(u)^K=\sum_{d\mid u}f(d)\) with \(f\) supported on squarefree \(d\), \(f(p)=(1-1/p)^{-K}-1=O_K(1/p)\). Then \(\sum f(d)/d\) converges by its Euler product, so \(\sum_{u\le H}g(u)^K=O_K(H)\). Each distance to a fixed offset is taken at most twice; Hölder's inequality bounds the sum over \(x\) of the product in the displayed formula by \(O_K(H)\).

Consequently some choice of the small-prime residues leaves \(O_K(H/\log H)\) unwanted sites, while using at most \(\sqrt H\) primes. One can choose this assignment deterministically by conditional expectations, at each prime choosing a legal residue that does not increase the expected final number of holes. Cover each remaining site with a distinct prime \(>H\); these singleton guards cannot hit a required point, and a large fixed constant times \(H\) supplies enough primes by the prime number theorem. CRT gives one progression for the two windows, retaining the original base phase. Its required linear forms remain admissible at every prime because the prescribed residue avoids all required offsets, and any unassigned prime has more residue classes than required offsets.

## No certificate can avoid a Jacobsthal cost

The long gap in each window has size \(2M+4\). Its \(2M+3\) interior positions are consecutive and all must be covered by the base and guard primes. Choose one integer start in a satisfying CRT phase. Then that entire run is divisible site by site by the product of these primes. [Iwaniec's Jacobsthal bound](https://www.degruyterbrill.com/document/doi/10.1515/dema-1978-0121/html) bounds such a run by \(O(r^2\log^2 r)\), where \(r\) is the number of distinct primes. The base wheel contributes only a fixed number, so the added primes number \(\Omega(\sqrt M/\log M)\).

The same proof applies to other bounded-size required tuples separated by long gaps. It separates the exact translation frontier with singleton guards from the different problem of choosing many-site guards, and turns the latter into a quantitative cover problem without producing a prime witness.

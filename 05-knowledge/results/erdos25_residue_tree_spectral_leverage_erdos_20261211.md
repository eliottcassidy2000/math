# A marked residue tree bounds within-conductor concentration in Erdős #25

**PROVED, restricted phased-block model. Unrestricted Erdős #25 remains OPEN.** This removes the common-residue requirement in [the delayed conductor estimate](erdos25_delayed_conductor_variance_erdos_20261211.md), at a cost measured by the actual marked branch structure rather than by the number of congruences.

## Local readout

For a finite block of residue classes modulo divisors of \(P\), let \(f\) be the full union mask, \(b\) its Haar mean, \(D\) the smallest of the moduli, and \(E_d\) its normalized Fourier energy at exact conductor \(d\mid P\). For each \(p^a\Vert P\), mark the cylinder \(x\equiv a_q\pmod {p^{v_p(q)}}\) for every block modulus with \(p\mid q\). Build the finite \(p\)-ary tree of these marks (least significant digit first). A child is **active** if its own cylinder or a descendant is marked. At every node, keep all active children separate and amalgamate the inactive siblings into one terminal cell. If there are no active children stop. Stop also at depth \(a\).

Let \(\mathcal S_{p,k}\) be the list of active-child sets \(S\subseteq\mathbb F_p\) at parents of depth \(k-1\); parents not reached act as empty sets. For \(u\ne0\bmod p\), put
\[
 \ell_{p,k}(u)=p^{-(k-1)}\sum_{S\in\mathcal S_{p,k}} h_S(u),\qquad
 h_S(u)=\frac{|S|}{p}+
   \frac{|\sum_{v\in S}e^{2\pi iuv/p}|^2}{p(p-|S|)}.
\]
The conventions are \(h_\emptyset=0,\ h_{\mathbb F_p}=1\). Let \(L_{p,k}=\max_{u\ne0}\ell_{p,k}(u)\). The mean leverage at the primitive characters of conductor \(p^k\) is exactly
\[
 \frac{\sum_{S\in\mathcal S_{p,k}}\min(|S|,p-1)}{\varphi(p^k)},
\]
and its maximum is at most twice that mean. Define
\[
 B_{\rm tree}=\sum_{1<d\mid P}d E_d\prod_{p^k\Vert d} L_{p,k}.
\]
Then, for a uniform translation of this block, the expected largest normalized **delayed** prefix count is at most \(2b+\sqrt{8B_{\rm tree}/D}\). Any finite or countable collection of such blocks with distinct moduli and summable \(b+\sqrt{B_{\rm tree}/D}\) has almost sure natural density of the union equal to its realized full profinite mass. The block phases can have arbitrary joint dependence. Starts must obey \(n\ge q\) as in [Conjectures.io #25](https://conjectures.io/problems/erdos25-erdos-25), and arbitrary further finite delays are allowed.

## Why this works

On \(\mathbb Z/p^a\), functions constant on the terminal cells form a subspace \(V\). Every original cylinder is a union of cells. Conditional expectation onto the residues modulo \(p^k\) preserves \(V\): on a terminal cell comprising several siblings, a shallower projection has a common ancestor, while a deeper projection of a cell-constant function is already constant on those siblings. Thus \(V\) also decomposes by the orthogonal martingale differences, which are the exact \(p^k\) conductor spaces.

Fix a primitive conductor-\(p^k\) character. Within a parent at depth \(k-1\), its child values are a common unit factor times the \(p\)-th roots at frequencies \(uv\). The projection to \(V\) preserves its value at an active child and replaces all inactive values by their average. Since the sum of the \(p\)-th roots vanishes, the conditioned squared norm is precisely \(h_S(u)\). Average over parents. For \(m=|S|<p\), the local dimension in the exact difference space is \(m\) (for \(m=p\), it is \(p-1\)). The trace identity gives the mean stated above. For \(m\le p/2\), triangle inequality yields \(h_S\le m/(p-m)\le2m/p\); for larger \(m\), \(h_S\le1\) suffices, including \(m=p\). Hence the local factor is never more than twice its orbit mean.

By CRT the block mask belongs to the tensor product of the local spaces. Its exact-conductor \(d\) component belongs to the tensor of the corresponding local martingale differences (constant component at the excluded primes). The normalized squared Fourier coefficient at any character of exact conductor \(d\) is bounded by \(E_d\prod_{p^k\Vert d} L_{p,k}\), by Cauchy–Schwarz against the tensor of projected characters. This is a bound on the actual mask; there is no assumption of unit invariance or a random unit dilation. For one compatible path at each prime, every active level has one marked child in one parent and \(L_{p,k}=1/\varphi(p^k)\), recovering the previous estimate.

Parseval in the random phase and the exact geometric-kernel bound \(\sum_{1\le u<d}|N^{-1}\sum_{n\le N}e^{2\pi iun/d}|^2\le d/N\) give variance at most \(B_{\rm tree}/N\). The delayed count is zero below \(D\); for larger \(N\), round up to \(2^kD\) and dominate with twice that full average. Sum the mean squares of its deviations on these geometric checkpoints and take a square root. Finally the sum of the block maxima is a.s. finite by Tonelli, its tails uniformly control the omitted delayed blocks, and finite-block density limits increase to the profinite union mass.

## Non-compatible examples missed by the previous entropy condition

In the previous squarefree Poisson construction at level \(L\), add a fresh prime \(p\) growing with \(L\) to every modulus of each block. Make \(p-1\) separate alphabets of very large primes within the block, one for every nonzero residue \(v\bmod p\). The modulus for a product \(d\) of \(2L\) primes from alphabet \(v\) is \(pd\), with residue \(v\bmod p\) and \(0\bmod d\). All moduli are distinct; no bounded number of common-residue subfamilies can cover these blocks, since different labels cannot share a subfamily.

Each alphabet can give conditional block mass within a factor two of \(\rho_L=\Pr(\operatorname{Pois}(L)\ge2L)\), by the coupling in the earlier note. Therefore the full block mass is comparable to \(\rho_L\). The only prime with more than one label is \(p\); the new \(B_{\rm tree}\) is at most \((p-1)(P/\varphi(P))b\). The elementary bound \(P/\varphi(P)\le 2\exp(2p(L+1))\) is independent of how large the fresh primes are chosen, so choose them large enough that \(Db\ge(p-1)P/\varphi(P)\). Taking \(\lceil 1/(L^2\rho_L)\rceil\) blocks per level makes \(\sum b\) finite and \(\sum b\log(1/b)\) infinite as before. This example can alternatively be split along the disjoint \(p\)-labels; it illustrates scope, not a lower bound against arbitrary weighted splitting.

## Finite check

Checked the local identity on 96 templates and 2,712 primitive-character readouts, using exact integer arithmetic. Replay below independently computes the projection using the full terminal cells, and compares with the branch formula modulo the cyclotomic polynomial of the conductor.

~~~python
from math import factorial
seed, cases, checks = 7259, 0, 0
def rng(n):
    global seed
    seed = (25173*seed+13849) % 65536
    return seed % n
for p,A in [(2,4),(3,3),(5,2),(7,2)]:
    P = p**A
    for trial in range(24):
        marks = []
        for j in range(trial%11):
            k = 1+rng(A)
            marks.append((k,rng(p**k)))
        leaves, levels = [], [[] for _ in range(A+1)]
        def walk(k,a):
            if k==A:
                leaves.append([a])
                return
            q = p**k
            S = [v for v in range(p) if any(l>k and r%(p*q)==a+v*q for l,r in marks)]
            levels[k+1].append(S)
            other = [x for x in range(a,P,q) if (x//q)%p not in S]
            if other:
                leaves.append(other)
            for v in S:
                walk(k+1,a+q*v)
        walk(0,0)
        for k in range(1,A+1):
            d = p**k
            h, W = d//p, P*d*factorial(P)
            for u in range(1,d):
                if u%p == 0:
                    continue
                c = [0]*d
                for cell in leaves:
                    for x in cell:
                        for y in cell:
                            c[(u*(x-y))%d] += W//(P*len(cell))
                for S in levels[k]:
                    m = len(S)
                    c[0] -= m*(W//d)
                    if 0<m<p:
                        for x in S:
                            for y in S:
                                c[((u*(x-y))%p)*h] -= W//(d*(p-m))
                # degree < d and divisible by 1+X^h+...+X^((p-1)h)
                assert all(c[r+v*h]==c[r+(p-1)*h] for r in range(h) for v in range(p-1))
                checks += 1
        cases += 1
assert (cases,checks)==(96,2712)
~~~

**Boundary of the result:** a legal tree can have many active branch directions and energy on conductors meeting many of them. A general #25 proof would still need a deterministic tail estimate or a way of ruling out excessive joint energy using the actual union operation and activation constraint. The projector bound alone ignores that Boolean structure.

Archive prompts, not mathematical dependencies: the [May pair automaton correction](https://github.com/eliottcassidy2000/math/commit/43da82d6228b9b51a80602c1f08fb6b9d03a5709) suggested checking terminal-state behavior independently of the compressed replay; the [June p-adic cover tree](https://github.com/eliottcassidy2000/math/commit/b0e52ece1654f5bad86e363d10ac4c55d399749c) suggested taking resonance at the actual tree level; the [October Ramanujan harmonic-weight session](https://github.com/eliottcassidy2000/math/commit/7f331c46e5b3e43c80c752dd2b89f8d7967012ac) suggested separating inactive branches before counting frequency mass.

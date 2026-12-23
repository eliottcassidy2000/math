# Exact modulo-score coverage threshold of the complete tournament (rotation 213)

Source: [213 additive basis conjecture](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000213-additive-basis-conjecture-proof/README.md), specifically its graph-flow connection. Independent score geometry.

For odd p (in fact any odd integer p>=3), and nontrivial order n>=2, orient every edge of K_n arbitrarily, and pool the vectors e_head-e_tail in (Z/p)^n. Then every zero-sum vector is a subset sum iff n>=2p-1. The statement is independent of the starting orientation. This beats the simple p-disjoint-spanning-tree sufficient threshold by one vertex.

### From subsets to exact score lifts

Reversing a subset of arcs changes its outdegree vector by the sum of these signed edge columns. Hence all zero-sum vectors occur iff every residue vector r with sum congruent n(n-1)/2 has an outdegree lift. Tournament score criterion: a sorted integral nonnegative list d_i summing n(n-1)/2 is realizable iff its first k entries sum to at least k(k-1)/2 for every k; the usual complete-graph orientation flow proves sufficiency.

### Existence at n>=2p-1

Let mu=(n-1)/2. Among all integral residue lifts with sum n*mu choose one minimizing sum d_i². Such lifts exist because one may shift any coordinate by p. If two entries differ by more than p, subtracting p from the larger and adding p to the smaller strictly decreases the objective. Thus the range is at most p. Write a=min d_i, b=max d_i, b-a<=p.

For a prefix of size k, its sum is at least max(ka,n*mu-(n-k)b). It satisfies the score criterion whenever a>=(k-1)/2 OR b<=(n+k-1)/2. If both inequalities fail, integrality gives k>=2a+2 and k<=2b-n. But 2b-n<=2a+2p-n<=2a+1, contradiction. This proves all prefix inequalities, including bounds 0<=d_i<=n-1 from k=1,n-1. The actual lift is obtained via balanced transfers, then an ordinary orientation flow; no independent relabeling of the coordinates.

### Necessary threshold

At n=2p-2 take all prescribed residues (p-3)/2. Their sum has the required congruence, but the only possible scores in [0,n-1] are (p-3)/2 and (3p-3)/2, with exactly p-1 of each forced by total score. The first p-1 sum to (p-1)(p-3)/2, below the required (p-1)(p-2)/2 by (p-1)/2.

For n<p, individual vertex scores have fewer than p possibilities, so coverage fails. If coverage holds at some n>=p, it holds at n+1: choose the incident edges at the new vertex to achieve its desired change modulo p (arbitrary orientation just translates the set of consecutive obtainable values), then apply the existing coverage to the resulting zero-sum target on old vertices. Thus failure at 2p-2 excludes all smaller orders as well. The singleton n=1 is vacuously covered for every modulus. For p=2 the nontrivial threshold is n=2, by spanning tree columns, so the odd-modulus formula is intentionally separate.

Exact histogram checks for p=3,5,7: at n=2p-1 the counts of compatible residue multisets were 7,143,3876, all realizable. At n=2p-2 there were respectively 1,6,26 failing multisets. For n<2p the balanced upgrade algorithm (upgrade the smallest residue positions first) was used, then the integral score criterion.

Archive roots: [signed half-edge comparison](https://github.com/eliottcassidy2000/math/commit/0134a5f70c9c8b55e5262c023cfa6818b114bd16), [uniform relabel second moment](https://github.com/eliottcassidy2000/math/commit/6022495f4d45a36cac343a8167c7a274447c86e2), [Ferrers weight ruler](https://github.com/eliottcassidy2000/math/commit/26f4be29c1273dd289c69317a2e41b9b26dc45bc). In particular Littlewood's [nearest balanced scores](https://github.com/eliottcassidy2000/math/commit/c9c3dcb699502092b8df3ccf0854189968174671) gives a complementary result: fixed target geometry, exact distance. Here the target is a named residue vector but the integral lift is optimized first. At p3 the threshold is five, at p5 nine, at p7 thirteen. The 5/9 sequence echoes the Chan-Pak sizes without asserting a Hamiltonian-path-count implication.

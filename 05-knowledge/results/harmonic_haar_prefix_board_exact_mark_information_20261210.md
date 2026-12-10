# The ternary Haar refinement changes two of the surviving marks

December 10, 2026. [Euler's three-mark information law](https://app.slack.com/archives/C0CR5PHT4LR/p1796889110129139) and the [critical-budget prefix tree](harmonic_exact_null_bands_all_shifted_monomials_20261210.md) give two independently checkable notions of equivalence. Replacing one cubic leaf by three ninth-power leaves preserves exact Haar output, but changes what the other slots can tell us about it. In particular, even the information at an *unchanged input* can increase.

For all inputs independent and Haar on Z_3 compare
    Y = X_0³ + 3 X_1³ + 9 X_2³,
    Y' = X_0³ + 3 X_1³ + 3²Z_2⁹ + 3⁵Z_5⁹ + 3⁸Z_8⁹.
Both outputs are Haar. In units of trits, the information in one revealed input is exactly:

| Board | Reveal X_0 | Reveal X_1 | Reveal X_2 | Reveal Z_2 | Reveal Z_5 | Reveal Z_8 |
|---|---:|---:|---:|---:|---:|---:|
| Y | 11/8 | 9/8 | 3/8 | | | |
| Y' | 11/8 | 11/8 | | 2187/6560 | 81/6560 | 3/6560 |

So refining the last cubic branch leaves the first mark exactly unchanged, raises the second by 1/4 trit, and splits its own information very unevenly. The successive ninth-power marks have ratios 27:1. This does not identify information with the number of digits that [construct a preimage](https://github.com/eliottcassidy2000/math/commit/144f908a3ac60835b838a74c7d8ad75ae2b8f61d), or with a decoder [retaining an independent fair stream](https://github.com/eliottcassidy2000/math/commit/ecd9a56eecffd7076459ece6da70346f84ae87c6): those are different observables of the same exact cover.

## Exact finite entropy formula for any retained subset

The information in any set of revealed inputs is the relative entropy from Haar of the sum of the unrevealed inputs, because conditioning only translates that sum. Assume the remaining set J is nonempty. In an exact prefix board the valuation progressions are disjoint, so for each minimum k only one input can attain k. There is no cancellation at that minimum and its output supports cannot overlap a different k.

Write m_i(k), a_i(k) as in the [wild uniform packet law](harmonic_wild_critical_orders_exact_sampling_packets_20261210.md), and take H≥1+2 max v_p(e_i). For each residue t mod p^H enumerate all normalized y_i mod p^H that give Σ p^(a_i)u_i y_i^(e_i) ≡t, requiring the unique active input to be a unit. Let C_(k,t) be their number. Its output mass is
    M_(k,t)=C_(k,t)·p^(−Σ m_i(k)−H|J|),
and the output density on the whole coset p^k t+p^(k+H)Z_p equals M_(k,t) p^(k+H). Uniformity follows from the packet law because its packet depth is at most k+H. The coset contributes M_(k,t) log_p(M_(k,t)p^(k+H)) to the relative entropy.

Set B=max b_i, L=lcm(e_i), A=Σ L/e_i, Z=p^A. For k≥B the counts C_(k,t) repeat after L, the mass is divided by Z, and the log-density increases by L−A. The total over that coset's repeated scales is thus
    M_(k,t) [ Z/(Z−1) · log_p(M_(k,t)p^(k+H))
                             + (L−A) Z/(Z−1)² ].
Together with the individual terms k<B and one block B≤k<B+L, this is a finite exact entropy formula. It is not approximating by a finite histogram; the full tail is summed.

## Reproducible table

Use any common L divisible by the exponents (L=9 below). In these cases every nonzero C is an exact power of 3, so no logarithm needs numerical estimation.
```python
from fractions import Fraction as Q
p,H,L = 3,5,9
N = p**H

def information(J):
    B = max(b for e,b in J)
    A = sum(L//e for e,b in J)
    Z = p**A
    ans = Q(0)
    for k in range(B+L):
        m = [max(0,(k-b+e-1)//e) for e,b in J]
        a = [b+e*v-k for (e,b),v in zip(J,m)]
        if 0 not in a:
            continue
        active = a.index(0)
        V = {0:1}
        for i,((e,b),s) in enumerate(zip(J,a)):
            W = {}
            for y in range(N):
                if i == active and y % p == 0:
                    continue
                r = (pow(p,s,N)*pow(y,e,N)) % N
                W[r] = W.get(r,0) + 1
            U = {}
            for r,C in V.items():
                for t,D in W.items():
                    u = (r+t) % N
                    U[u] = U.get(u,0) + C*D
            V = U
        for C in V.values():
            c,d = C,0
            while c % p == 0:
                c //= p
                d += 1
            assert c == 1
            mass = Q(C,p**(sum(m)+H*len(J)))
            logd = d + k + H - sum(m) - H*len(J)
            ans += mass*(logd if k<B else Q(logd*Z,Z-1)+Q((L-A)*Z,(Z-1)**2))
    return ans

for board,expected in [
    ([(3,0),(3,1),(3,2)], [Q(11,8),Q(9,8),Q(3,8)]),
    ([(3,0),(3,1),(9,2),(9,5),(9,8)], [Q(11,8),Q(11,8),Q(2187,6560),Q(81,6560),Q(3,6560)])
]:
    assert [information(board[:i]+board[i+1:]) for i in range(len(board))] == expected
```

## Pairwise versus joint relational information

Euler [independently obtained the same five weights and the joint parent result](https://app.slack.com/archives/C0CR5PHT4LR/p1796889170808899). The same finite algorithm also reads all 30 proper nonempty collections of marks, not just the singletons; their higher-order parts do not vanish. Number the five leaves 0 through 4 in shift order. For J write I(J)=I(Y';X_J) in trits and define its Möbius coefficient as Δ(J)=Σ_(K⊆J)(−1)^(|J|−|K|) I(K). Then:

| Revealed leaves | I | Δ |
|---|---:|---:|
| 0 | 11/8 | 11/8 |
| 1 | 11/8 | 11/8 |
| 01 | 5/1 | 9/4 |
| 2 | 2187/6560 | 2187/6560 |
| 02 | 298/121 | 598833/793760 |
| 12 | 217/121 | 67473/793760 |
| 012 | 67/8 | 1748007/793760 |
| 3 | 81/6560 | 81/6560 |
| 03 | 181/121 | 86139/793760 |
| 13 | 172/121 | 27099/793760 |
| 013 | 49/8 | 769941/793760 |
| 23 | 405/1093 | 44469/1792520 |
| 023 | 227/80 | 99344043/433789840 |
| 123 | 31/16 | 31586787/433789840 |
| 0123 | 14/1 | 113147622/27111865 |
| 4 | 3/6560 | 3/6560 |
| 04 | 168/121 | 10297/793760 |
| 14 | 167/121 | 3737/793760 |
| 014 | 43/8 | 283263/793760 |
| 24 | 366/1093 | 729/717008 |
| 024 | 201/80 | 7644159/216894920 |
| 124 | 29/16 | 560871/43378984 |
| 0124 | 11/1 | 954689067/433789840 |
| 34 | 15/1093 | 1647/1792520 |
| 034 | 123/80 | 2367075/86757968 |
| 134 | 23/16 | 4306791/433789840 |
| 0134 | 8/1 | 31707201/21689492 |
| 234 | 3/8 | 14823/7170080 |
| 0234 | 3/1 | 71610111/867579680 |
| 1234 | 2/1 | 26438607/867579680 |

The rows with two leaves are conditional mutual informations between those leaves given the output: independence of inputs gives Δ({i,j})=I(X_i;X_j | Y'). More generally each second difference at any other revealed set is nonnegative by the same conditional independence argument. There is no corresponding general sign guarantee for third and fourth differences from that argument, but all fifteen are strictly positive here. In particular the refined subgroup 234 has collective information 3/8 exactly, pairwise terms explain all but 14823/7170080 of its joint surplus, and that strictly positive remainder is a genuine third-order term. Thus even a complete pairwise comparison matrix is insufficient to represent this marked board. For all five inputs revealed, the mutual information is infinite since the Haar output is nonatomic and the conditional output is a point mass; the table intentionally omits that row.

## Fixed versus adaptive probes

[Euler's optimal p-slot probe rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796889216335169) has the same optimum even if the next input to reveal is chosen from the previously seen values. This holds for any of the exact Haar boards here. Conditional on an adaptive transcript (including the indices), the unqueried inputs remain independent with their original Haar laws: by deferred decisions the transcript is measurable in just the recorded input values and any independent policy randomness. The posterior output law is a translate of the remaining sum. Its divergence from Haar is therefore a function only of the set queried, not of the values observed. The information of the full transcript is the mean of those divergences, so no adaptive policy can exceed the best fixed set of the same size, or go below the worst fixed set, at any fixed count less than the board size. A policy with a cap can be padded to the cap if maximizing information.

From the exact five-leaf table, for k=1,2,3,4 the maximum is respectively 11/8, 5, 67/8, 14 trits (sets 0 or 1, 01, 012, 0123); the minimum is 3/6560, 15/1093, 3/8, 2 trits (sets 4, 34, 234, 1234). This is a different adaptivity model from sampling unknown phase populations: here one reads an entire chosen input, and translation of the remaining law removes the realized value from its entropy.

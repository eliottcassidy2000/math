# Near-Moore saturated odd-hub charts from Bose–Chowla differences

Apply [the programmable reflection chart](./hadamard_erdos19_odd_circulant_contact_compiler_20261212.md) with r=q for any odd prime power q. One obtains a connected, q-regular bipartite intersection graph of girth six on q²−1 hubs per bank. The physical hypergraph has q(q²−1) labels, no private sites, and exactly q²−1 colors for 2(q²−1) odd hubs. The bank size is asymptotically optimal: distinct ordered nonzero differences already require L≥q(q−1)+1.

Set L=q²−1 and take a generator θ of the multiplicative group of F_(q²). Use the q discrete logarithms of θ+a for a in F_q, as in [the Bose–Chowla construction](https://arxiv.org/abs/2104.12711). The nonzero directed differences are all distinct: equality gives (θ+a)(θ+d)=(θ+c)(θ+b), hence a+d=c+b and ad=cb because θ has degree two. The equality of unordered pairs then gives equality of the original ordered ratios unless they are the trivial ratio. No nontrivial ratio is in F_q^*: if (θ+a)/(θ+b) is a base-field scalar, comparing the coefficient of θ makes it 1. There are q(q−1) directed differences, exactly the cardinality of the complement of F_q^* in the big multiplicative group. Therefore all offsets outside the exponent subgroup of F_q^* occur, including the generator 1. The contact graph is connected. Translate all offsets by one common residue so that their sum is 1; gcd(q,L)=1 makes this possible and the translation leaves all differences unchanged. Now apply the chart compiler. Girth is six by the universal three-offset circuit in that note.

## An even-clock obstruction sharper than difference counting

For any r-element modular Sidon set in Z/L with L even, write a,b for its numbers of even and odd elements, s=a−b and R=r(r−1). There are (r²−s²)/2 odd differences and (r²+s²−2r)/2 nonzero even differences. Neither residue 0 nor the self-inverse residue L/2 can occur: the latter would be obtained in both directions. Consequently
```
L >= R + (r−s²) + 2*[L/2 odd],
L >= R − (r−s²) + 2 + 2*[L/2 even].
```
In particular a short even clock requires the parity imbalance squared to be close to r. This missing-mode constraint is independent of the reflection-chart compiler and can strengthen the Moore count. For r=5 it excludes bank size 22, and for r=7 it excludes 44.

An exhaustive normalized modular Sidon search (translate a first element to 0; check every increasing subset, rejecting a partial set immediately when a directed difference repeats) gives the exact smallest even bank sizes 8,24,48 for r=3,5,7 respectively. In the only residual case r=7,L=46 there are 54,362 surviving partial nodes and no solution. At the three attained sizes the respective raw offset sets are {0,1,3}, {0,1,3,9,20}, and {0,1,3,15,20,38,42}; all have a directed difference 1 and their sum is made 1 by translation. These are minima for this even cyclic contact mechanism, not for all graph constructions with girth six.

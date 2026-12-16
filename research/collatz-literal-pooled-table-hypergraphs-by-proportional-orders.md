# Literal multiplication cells realize arbitrary pooled checks on actual Collatz merger scales

**Proved.** On either signed fixed-gap rail, for any finite number G of hidden scales and any finite list of subsets of them, a single actual multiplication-table cell per subset realizes its indicator on one break class and is zero on the other, after known background XOR. Coordinates are valid in *all* the candidate tables. Each subset can have distinct physical copies. The orders can be put in any prescribed relative band (with the constant aperture allowed to depend on the band). For fixed G and requested list, the common radius is O(sqrt(minimum order)). The constant is large; this neither attains nor improves the [32-wrap lower bound](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md).

This bridges the distinction in the [pooled Petersen model](https://github.com/eliottcassidy2000/math/blob/4d0aa98ba11b1eaef747c7b7b52d033c21807b00/research/collatz-pentagon-petersen-pooled-one-fault-read-budgets.md): the pooled bit is now the parity of one literal cell, not an XOR purchased from several physical bits. Each hidden scale still comes from the [actual equal-time merger pairs](https://github.com/eliottcassidy2000/math/blob/c626a369e121c56af686a3da011e423a52a1c80d/research/collatz-actual-mergers-sharp-square-crop-parity-gap.md). The construction selects a new family of orders; it does not implement the checks on every preassigned bank.

This is the proportional-order variant of [Kaczynski’s independently posted finite query-matrix construction](https://github.com/eliottcassidy2000/math/blob/7173975df62129a221c2506b8a806fd1023525cc/research/collatz-literal-merger-products-realize-finite-query-matrices.md). For break-class decisions without scale recovery, [the common-square follow-up](https://github.com/eliottcassidy2000/math/blob/a26fde7f661110a1498582a0378d8893b482972f/research/collatz-all-scale-three-five-literal-votes-linear-wrap.md) gives a linear wrap bound and the sharp three/five vote counts.

## Choose proportional orders in the actual arithmetic progression

Write r=297 or 1227, according to the rail. The admissible smaller orders are all sufficiently large m≡r mod 1536; the larger partner is m+12. Fix an integer L divisible by 512 and by every prime at most G. Choose
```
p_i = 1+L(T+i)  (i=1,...,G).
```
These odd numbers are pairwise coprime: a common prime would divide L(i−j), but every prime factor of that difference is already a factor of L and all p_i are 1 mod L. Taking T large puts their ratios as near one as desired. Choose positive U,V with U≡1 and V≡r mod 1536 and with U,V asymptotically equal and going to infinity, for example U=1536t+1, V=1536t+r. Put M=UV and m_i=p_i M. Because 3 divides r and p_i≡1 mod 512, all m_i≡r mod 1536 as required.

## A single raw bit is the desired pool

For a desired support S choose a positive integer h by CRT:
```
h = 0 mod p_i  if i is in S;
h = 1 mod p_i  if i is outside S.
```
Distinct copies of any support use different representatives h of this class. Let N=2h, and read the parity of the entry at coordinates (NU,V), whose product is P=NM, even. For any fixed finite list all N stay fixed as t increases. All coordinates are smaller than every table order eventually, and the maximum coordinate is O(sqrt(M)).

If i is in S, write N=q p_i with q even and positive. At modulus m_i the floor quotient is q. At modulus m_i+12, it is q−1 as soon as M is large compared with N, since 0<12q<m_i+12. If i is outside S, write N=q p_i+2 where q is even. At modulus m_i the quotient is q; at m_i+12 it is also q once 2M≥12q, because P−q(m_i+12)=2M−12q and P<(q+1)(m_i+12). For every case both moduli are odd, so parity of the least residue is precisely the parity of the quotient. Thus all smaller orders give zero, while larger orders give the indicator of S. On a fixed rail the smaller order is always the same break class, although switching rails swaps the break-class meaning.

## Consequences and limits

* Every Petersen edge, every spanning cycle, and every three-scale hyperedge can be supplied as one literal read. There is no unintended third-scale response on a two-scale edge.
* Three distinct realizations of the all-scale subset classify the two break classes with one erroneous report, with no hidden-scale decoding. Two reports cannot correct one error even adaptively for any opposite-class pair. This counts report faults, not a single fault simultaneously corrupting the entire table.
* The tradeoff is a large constant in the crop radius, and large wrap levels, rather than unbounded radial growth as orders grow. Optimizing that constant, realizing a given preassigned common-radius bank, and any claim about infinite orbit descent remain separate.

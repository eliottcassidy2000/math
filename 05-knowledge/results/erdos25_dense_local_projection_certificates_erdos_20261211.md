# Erdős #25: small quotient projections can require arbitrarily many earlier rules

**Proved local obstruction, with a global limitation.** A single genuine first-owner sieve with distinct original moduli can realize every finite recipe of quotient exclusions. Its least exact period can be \(qL\), yet its projection to period \(q\) can have width \(1/q\) while every subfamily of fewer than \(L\) earlier rules has full projection at every period at most \(q\). Conversely the simplest repeated-period realization of a one-address first cell cannot recreate the superlogarithmic abstract row obstruction on logarithmically dense owner moduli.

## 1. Realizing a prescribed quotient row

Specify finitely many exclusions \(k\not\equiv b_i\bmod d_i\), with no restriction on whether the positive integers \(d_i\) repeat. Pick distinct primes \(p_i>\max_i d_i\) and an extra prime \(p_0\) larger than that maximum, distinct from all \(p_i\). Put \(m=p_0\prod_i p_i\), with residue \(a_m=0\); for each exclusion use the earlier modulus \(j_i=d_ip_i\) and residue \(a_{j_i}=mb_i\bmod j_i\). Then \(j_i<m\), the \(j_i\) are distinct because only \(j_i\) has the factor \(p_i\), and \(\gcd(j_i,m)=p_i\). On \(n=mk\) the earlier rule is consequently equivalent to the desired exclusion. It is already active at every such point with \(k\ge1\). Thus the resulting finite activated sieve induces exactly the recipe at its last owner. This is a converse at one row to the standard [first-kill quotient](https://www.ulam.ai/research/erdos25.pdf), not compatibility of infinitely many rows.

## 2. A coarse guard with no small local certificate

Fix \(q\ge2\) and a prime \(L>q\). In period \(qL\), ban individually all residues not equal to \(1\bmod q\), and ban one additional residue equal to \(1\bmod q\). Apply §1. The survivor set has \(L-1\) residues in a single class mod \(q\). Any period must be a multiple of \(q\) by preservation of that class; translation on that class modulo \(qL\) must preserve its one missing point, hence the least period really is \(qL\). Its projection to period \(q\) has width \(1/q\).

On the other hand fewer than \(L\) individual bans cannot exhaust any whole \(q\)-fiber, since every fiber has \(L\) lifts. Thus their survivors project onto all \(q\) classes. For any positive \(d\le q\), the projection depends only on \(\gcd(d,qL)\), which divides \(q\) because \(L>q\); it too is full. The argument works for any integer \(L>q\) all of whose prime factors exceed \(q\), and the same finite example below works at \(q=2,L=3\). Consequently the search for [short quotient guards](erdos25_short_quotient_first_cells_erdos_20261211.md) cannot in general be based just on bounded-size subfamilies of earlier constraints.

Exact fixture: take \(m=17017=7\cdot11\cdot13\cdot17,\ a_m=0\), and \((j,a_j)=(42,0),(66,44),(78,52),(102,17)\). The four quotient bans mod 6 are \(0,2,4,5\), leaving \(1,3\), with exact period six and period-two image \(\{1\}\). Each of the eleven subfamilies of size at most two has both parities in its image.

## 3. A repeated-period obstruction to scaling up

Fix an actual owner \(m\). There are at most \(\tau(m)\) earlier rules with any fixed reduced modulus \(D=j/\gcd(j,m)\), regardless of compatibility or residue: each is \(j=Dg\) for a distinct divisor \(g\mid m\). More precisely these are among the \(g\mid m\) with \(m/g>D\) and \(\gcd(m/g,D)=1\).

For a family of owners \(E\), suppose making the row sparse uses at least \(cD_m\) earlier rules of one reduced modulus \(D_m\), for fixed \(c>0\), with \(D_m/\log(2m)\to\infty\) along \(E\). Then \(\sum_{m\in E,m\le X}m^{-1}=o(\log X)\). Indeed, the count above gives \(\tau(m)\ge cD_m\). On every dyadic interval \([Y,2Y)\),
\[
 \sum_{Y\le m<2Y}\frac{\tau(m)}{m\log(2m)}=O(1),
\]
by \(\sum_{m<2Y}\tau(m)\le 2Y\sum_{a<2Y}1/a=O(Y\log(2Y))\). Thus \(\sum_{m\le X}\tau(m)/(m\log(2m))=O(\log X)\). For any \(B>0\), sufficiently late \(m\in E\) have \(\tau(m)\ge B\log(2m)\), so their reciprocal average has limsup \(O(1/B)\). Let \(B\to\infty\).

In particular if these rows each have a bounded number of first-cell addresses, the union of those hits has zero logarithmic density, since each address weighs at most \(1/m\). A lone surviving address modulo a superlogarithmic \(D_m\) obtained by individually banning the other \(D_m-1\) residues at that same reduced modulus therefore cannot produce a positive logarithmic spike. The result says nothing about mixed-period bans or an unbounded first-cell charge. These require additional shared geometry, and [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

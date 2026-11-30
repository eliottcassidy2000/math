# Overnight round 1: the exact black-defect polynomial

This is the first scheduled pass after [the baseline](README.md). The output is
\(F_P(z)=\sum_L z^{b(L)}\), over labelled linear extensions of the fixed poset.
The statistic \(b\) counts cyclic triangles after reversing incomparable pairs.
For the full cube, these are only the lines with a transitive endpoint; a blue
line with two distinct transitive endpoints contributes **two words**, not one
line. We compare exact work counts and make no speedrun leaderboard claim.

## 1. Two independent dynamic programs

In the generic ideal DAG put \(w_v=|U_v|-|D_v|\) and
\(K=-|P|-T_{\ge2}\), as in the baseline. Start with \(f_\varnothing=1\); when
appending v to the ideal I, add \(z^{-|I|w_v}f_I\) to \(f_{I+v}\). The intermediate
is a Laurent polynomial; the answer is \(z^K f_{V}\). This only visits legal
ideals. Direct enumeration of linear extensions and ordered triples checks
the entire polynomial for 1,099 acyclic masks through order five (some have
the same closure).

For two chains A and B of lengths p and q with the bridge \(a_i<_P b_j\)
(1-based), there is a more local positive recurrence. Let \(f_{u,v}\) count
partial paths through the first u vertices of A and v of B, with cost charged
when the middle vertex of a triple is emitted. The allowed grid is
\(0\le u\le p,0\le v\le q\) with \(u<i,v\ge j\) removed. Its exact number of
states is \((p+1)(q+1)-i(q-j+1)\). Set \(f_{0,0}=1\) and
\[
 f_{u,v}=z^{\,\min(v,h)(h-\min(v,h))}\,f_{u-1,v}
       +z^{\,\max(0,u-r)(p-r-\max(0,u-r))}\,f_{u,v-1},
\]
where \(h=j-1\) for \(u\le i\) and \(h=q\) otherwise, and \(r=i\) for \(v\ge j\)
and \(r=0\) otherwise. Omit a term whose predecessor does not exist, so the
corresponding shift is not needed there. The answer is \(f_{p,q}\).
If an A vertex is emitted, its incomparable B sites form the prefix of length
h; the cyclic triangles it contributes have one such B site before and one
after. The analogous B emission sees the A suffix of size \(p-r\).
A comparable cross-chain pair cannot have a common incomparable third site,
so no triangles are missed. This gives separate scope and a proof of agreement
with the generic recurrence; the replay checks all 100 indicated bridged
families with \(2\le p,q\le5\) against the direct enumerator.

## 2. A closed sum and the first black layer

A shuffle is determined by the nondecreasing sequence
\(0\le t_1\le\cdots\le t_p\le q\), with \(t_\ell\) the number of B sites before
\(a_\ell\). The guard is \(t_i<j\). The baseline positional law, with all A
before all B as a blue reference, gives this explicit expression:
\[
 F_P(z)=\sum_{t_i<j} z^{\sum_{\ell=1}^p[
     -t_\ell (p+1-2\ell+(q-j+1)[\ell\le i])
     +t_\ell(q-t_\ell)-i(t_\ell-j+1)_+]}.
\]
Indeed moving a B site before an A site creates an inversion from the reference,
and adds \(w(b_s)-w(a_\ell)\) to the defect; summing \(w(b_s)=q+1-2s-i[s\ge j]\)
through \(t_\ell\) gives the stated exponent. The sum is over the monotone
sequences specified above, not all free cell subsets. At \(z=1\), if \(p=q\) and
\(i=j\), swapping the two chains exchanges the two strict alternatives for the
bridge, so \(F_P(1)=\tfrac12\binom{2p}{p}\).

**Exact gap above blue.** For \(p=q=2h\) and \(i=j=h+1\), \(h\ge3\), the least
positive exponent of \(F_P\) is **\(3h-3\)**. View the bipartite incomparability
graph with edges oriented by L. The two sets of high-degree vertices
\(a_{>i}\), \(b_{<j}\) induce a complete bipartite core, each high vertex has
degree \(2h\), and every edge touches a high vertex. A vertex with both in-
and out-neighbors contributes their product to the defect: its neighbors
are in the other chain, and each such choice is one bad triple. If there is
a mixed vertex, some high vertex is mixed, since otherwise the connected
high core fixes both shoreline directions consistently and forces all
vertices pure. Moreover one mixed vertex cannot be the only one. Removing
any vertex leaves the graph connected (each high shore has at least two
vertices, and each low vertex meets the entire opposite high shore).
Purity on the remaining connected bipartite graph fixes one common direction
on each shore, hence forces the removed vertex pure as well. A mixed high
vertex costs at least \(2h-1\); a distinct mixed vertex costs at least \(h-2\),
because the minimum degree is \(h-1\). To attain equality, use the opposite
blue order \(b_{<j},a_{\le i},b_{\ge j},a_{>i}\) and swap its adjacent
\(b_q,a_{i+1}\). This pair is incomparable; only its arc is changed. The two
degrees are \(h-1,2h\) and the mixed contributions are exactly \(h-2,2h-1\).

## 3. Exact arithmetic and measurements

Under ordinal sum there are no cross-block bad triples, so \(F\) multiplies.
The replay tests sparse coefficient-pair convolution and an independent
Kronecker packing: for nonnegative polynomials a,b choose a binary digit width
strictly large enough that \(2^W>a(1)b(1)\); evaluate both at \(2^W\), multiply,
and unpack the coefficients without carries. This reduces the dense version
to integer multiplication on \(O(W(\deg a+\deg b+1))\) bits plus packing and
unpacking; the simple reference uses BigInt, not a claimed bit-complexity
implementation. The [Big O Speedrun Subset Sum board](https://bigospeedrun.com/subset-sum)
instead asks for a randomized word-RAM single-target decision on arbitrary
positive input integers. Its model and success criterion do not match this
exact counting problem with precedence constraints. Nor does packing
prove a new exact Fourier-transform bound.

The grid processes at most two incoming edges per ideal and keeps two rows.
With maximum defect bound \(D\), dense coefficient arrays cost \(O(pq(D+1))\)
arithmetic additions and \(O(q(D+1))\) working coefficients; the sparse replay
reports the actual number of additions. Coefficient bit lengths are not
unit costs. At order 64 the exact output counts **916,312,070,471,295,267**
extensions using **817 ideals**, **1,568 transitions** and **3,250,573**
coefficient additions. There are 8,034 attained weights, from zero to 8,300;
the first positive weight is 45, as predicted. Through order 64 these are
measured finite counts, not performance claims for unbounded width or all
tournaments.

Run `node round1.js`. Next scheduled stage: choose and compare locked frames with a
label-independent or explicitly marked tie-break; keep the two meanings of
blue separate.

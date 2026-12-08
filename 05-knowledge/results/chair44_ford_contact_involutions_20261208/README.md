# The two different 44-to-22 maps: Ford flags and Chair inverse contacts

This extends the [44-sheet divisor fold](../chair44_ford_balance_200_20261208/README.md)
and the archive's [marked Chair44 descent comparison](../twin_aliquot_signed_contacts_chair44_20261208.md).
The new comparisons are a literal incidence bijection for the Ford
problem, a checked obstruction to using **ordinary** contact reversal
as a Chair44 bijection, and an exact denominator-scale decoder.
The 44 sheets are missing from the signed *aliquot* reading, not
missing tile contacts in Chair44.

## 1. The 44 sheets really do form two marks on each of 22 contacts

Start with \(121=11^2\) grid intervals. Divide them into eleven slabs
of eleven intervals. Within each slab rescale to the denominator-11
row and redraw the reduced Ford circles. Its only adjacent tangent
edges are the left and right boundary edge. The coarsened 22 edges
therefore have labels \((j,s)\) with \(j\in\mathbb Z/11\) a slab
and \(s\in\{0,1\}\) its boundary side.

Each edge has two endpoint incidences, so the incidence set is
\(\{(j,s,e):e\in\{0,1\}\}\). The missing divisor fold has four
sheets at each site j/11; index them by \(h=0,1,2,3\). Then
\[
 (j,h)\longmapsto (j,\lfloor h/2\rfloor,h\bmod2)
\]
is a literal, reversible label map from 44 sheets to 44 incidences.
Forget only the endpoint and obtain precisely 22 edges. Equivalently
start with the row-44 numerator \(k=j+11h\). Its four sheet tags
also distinguish the one row-11 input and the three row-33 inputs.
The map deliberately identifies the **site index** on one side
with the **slab index** on the other; it is not an isometry or a
correspondence of Ford circles at equal coordinate positions.

In particular this is \(44=2\cdot22\) because we are passing from
edge flags (edge plus named end) to edges, not because a new
geometric point appeared. Of the 22 edges, only two were tangent
on the original 121 row: the far-left and far-right global edges.
Thus the 44 flags split into **4 inherited flags + 40 emergent flags**.

## 2. The author’s Chair44 atlas has a different ordinary inverse quotient

Use the [pinned Chair44 certificate](https://github.com/ioannist/six-birds-tiles/blob/d53d2245bc91c01cf81b6490a1cd6732e7f73bd3/certificates/candidate_certificate.json)
from [Tsiokos's proof submission](https://arxiv.org/abs/2609.19214).
A contact is a relative rigid motion \(g(x)=Ax+v\).
Exchange source and target frames and it becomes
\(g^{-1}(x)=A^{-1}x-A^{-1}v\).
The signed-permutation atlas is closed under this exact operation.

I checked the actual lists, including equality of the marked parent
list after dividing its translations by two:

| Atlas | Motions | Self-inverse | Two-element inverse orbits | Total inverse classes |
|---|---:|---:|---:|---:|
| Legal | 44 | 4 | 20 | 24 |
| Listed realized/closure subset | 30 | 4 | 13 | 17 |
| Omitted legal subset | 14 | 0 | 7 | 7 |

So **the ordinary Chair44 inverse quotient is 24, not 22**.
Four motions are fixed by inversion. In the certificate convention
\((Ax)_i=s_i x_{\pi_i}\), their \((\pi,s;v)\) data are
\[
(021,-++;400),\ (102,++-;000),\
(102,++-;004),\ (210,+-+;040).
\]
Each is an involutive nonidentity rigid motion. All four occur in
the listed 30-state subset. This is a finite inspection of the
author's certificate, not an independent verification of the full
aperiodicity proof. The 17 orbit count happens to agree with the
earlier signed contact reading of \(27,6,6,2\), but no map
between those particular sets is claimed.

There *is* an exact matching of **involution types** if we use
the relative Ford rule: keep the endpoint flags on the two inherited
edges fixed, and exchange the two endpoints on each of the twenty
new edges. This is four fixed flags and twenty two-cycles, just like
the legal Chair atlas. Any matching of the fixed sets and then the
two-cycle sets gives an equivariant bijection of these marked sets.
It does not preserve geometric incidence, translations, or tile
composition; the relative rule was explicitly defined using origin
scale, not ordinary edge reversal.

There is an obstruction even to organizing the Chair atlas into a
homogeneous 11-column ring with a shift respecting inversion. A shift
of order 11 with no fixed point would have to preserve the four
self-inverse contacts, which cannot be a union of length-11 shift
orbits. The relative Ford rule breaks the uniform shift for the same
reason: the inherited boundary flags are singled out. The ordinary
Ford endpoint swap has no fixed flags and has no such obstruction.

## 3. A valuation tag survives all prime-power grid changes

In the \(p^h\)-grid write an elementary edge as \(k,k+1\) before
division by \(p^h\), and clip \(v_p(0)=+\infty\) at h. When that
edge is viewed in a rescaled slab of \(p^r\) intervals,
\(1\le r\le h\), its two circles are tangent exactly when
\[
 r\le \max(v_p(k),v_p(k+1)).
\]
This follows by reducing the two consecutive numerators modulo
\(p^r\): coprimality of consecutive integers makes the Farey
determinant one just when one endpoint owns the whole \(p^r\)
packet. The right-hand side is a single integer tag encoding
all the scale decisions. At each r there are \(2p^{h-r}\)
tangent elementary edges in the rescaled slabs. Hence the number
whose **largest** tangent scale is r<h is
\(2(p-1)p^{h-r-1}\) for \(r\ge1\), while two last until h.
Edges tangent at no tested scale have tag zero. The positive
tags are distinguished by the tests “does it survive scale r?”
(and tag zero is distinguished from them all). Thus no further
identification of the realized tags can retain every such read.

At \(p=11,h=2\), exactly 20 contacts carry tag 1 and two carry tag 2.
This is the honest analogue of a scale-compatible **marked**
contact language here, not closure of the unmarked outline.

## 4. Other exact connections and the limits

* **Representation theory / tournament converse.** If an involution
  permutes n labels and fixes f of them, symmetric and alternating
  coordinate subspaces have dimensions \((n+f)/2,(n-f)/2\).
  Ordinary Ford endpoint exchange gives (22,22); Chair atlas inversion
  gives (24,20); the relative Ford rule gives (24,20) as well.
  Each fixed contact must be kept as a separate mark. This is the
  same bookkeeping principle as retaining self-converse fibers
  rather than assuming every tournament class is in a chiral pair,
  not an assertion that the Chair atlas is a tournament metagraph.
* **Aliquot doubling.** \(22=2\cdot11\) has proper-divisor sum 14;
  \(44=4\cdot11\) has proper-divisor sum 40. The step is
  \(s(44)=2s(22)+(1+11)=40\), because doubles of the old proper
  divisors leave the odd-divisor packet of 11 to be added.
  Thus the same two lengths return to the old 14 and 40 landmarks
  by an actual divisor operation. This is different from dividing
  44 into endpoint pairs or groups of Ford sheets.

Replay: pass the pinned author certificate to node replay.cjs.
It checks the two reversal quotients, parent rescaling equality,
finite prime-power grids, and the 44 labelled flag addresses.

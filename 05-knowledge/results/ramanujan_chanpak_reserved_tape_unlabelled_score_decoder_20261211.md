# The half-reserved +2 tournament tape has an unlabelled score decoder

**PROVED.** In the existing strong ten-vertex-base +2 family, add the
six initial B contacts, d variable contacts, and a terminal B guard of
length s. At each fixed order and known guard split, **the multiset of
outdegrees alone recovers the entire variable word if and only if
s >= d-1** (d>=1). The same multiset occurs on the two sides of the
literal +2 edit. In particular no labels, port marks or choice of side
are needed to recover the separate reserved tape.

Combine this with the
[half-reserved height selector](hadamard_chan_pak_half_reserved_contacts_common_height_interval_20261211.md):
use s=d and reserve every second variable contact. Any prescribed binary
word of length floor(d/2) is read exactly from either ordinary tournament's
score multiset, while both sides retain the original normalized height
approximation O((3/4)^d) in the common interval and differ by exactly two
Hamiltonian paths. Equivalently the independently prescribed tape can
represent any residue of any M<=2^floor(d/2) by binary coding.
This is a **score-derived** arithmetic read, not control of the
Hamiltonian path count modulo M, nor exact Chan–Pak placement.

## Exact transfer

Use the [nine-vertex lower seed](shannon_chan_pak_four_ports_cubic_physical_plus_two_20261211.md),
then prepend port 9 of type A as in the
[unbounded port alphabet](hadamard_chan_pak_unbounded_genuine_ports_symbolic_prefix_20261211.md).
On the resulting ten-vertex lower board the degrees of 0 and 1 are 5 and 6;
the edit 1→0 swaps those degrees. They see all added contacts identically,
so this swap persists. Every other old vertex has a degree independent
of the new word (4 and 8 see every added contact as an outneighbor,
3 and the old chain see every contact as an inneighbor).

Let m=6+d+s and number the added contacts j=0,...,m-1, from the start of
the transitive prefix. Their degrees are m+7-j for B and m+5-j for A:
each beats the five old ports, every later added contact, and respectively
three or one of the singletons. If e is the number of A contacts in the
variable word, the pivot degrees become 5+e and 6+e on both edit sides
as a multiset.

Write P(z)=sum_v z^(outdeg(v)), and P_B for the all-B board at the same
order (the same on either side). With J the A positions,
    
    P(z)-P_B(z)
      = (1-z^2) sum_(j in J) z^(m+5-j)
          + (z^5+z^6)(z^e-1).

Thus the *entire* score loss ledger is the polynomial

    R(z) = (P(z)-P_B(z))/(1-z^2)
         = sum_(j in J) z^(m+5-j) - sum_(i=5)^(e+4) z^i.

The second sum is empty at e=0. The first sum uses the d consecutive
exponents from s+6 through s+d+5, the rightmost contact being low-order.
Write W for the d-bit integer (A=1,B=0). At z=2 alone,

    R(2) = 2^(s+6) W - 32(2^e-1).

If s>=d-1 then e<=d<=s+1, so the second term is smaller than
2^(s+6). Therefore W=ceil(R(2)/2^(s+6)) directly from one integer score
evaluation and the all-B reference. Extract the alternate bits to read
the reserved tape. This separation does not assume that height is a
monotone function of the overall lexicographic word.

## Exact collision boundary

For two words with e<e' equal scores mean that the A-exponent set of the
second is exactly the first union the disjoint consecutive interval
[e+5,e'+4]. Conversely this interval addition leaves R and P unchanged.
For e=e' equal scores simply mean identical words. If s<=d-2,
take e=s+1 A's among the first d-1 variable positions and then change
the last variable B to A. This adds exponent s+6=e+5, giving a collision.
The example can change a reserved bit when the last variable position is
reserved. This establishes sharpness for full-word decoding, not
sharpness for every possible restricted choice of reserved projection.

## Archive and boundary

[S67](../../00-navigation/S67.md) distinguishes relational information
from compressed invariant data. Here the same coarse ordinary read
becomes injective *on words* after a sharp guard, but forgets the edit
side even then. [S237](../../00-navigation/S237.md) separates exact modular
memory from integer placement; that distinction is essential here.

The separate Hamiltonian parity failure can be read through
[Grinberg–Stanley, §7, Theorem 7.1 and proof](https://arxiv.org/html/2307.05569#S7):
the power-sum specialization counts odd cycle packings with a factor 2
per nontrivial cycle, so modulo four only the empty and single-cycle
terms survive. On our score-blind edit the two path counts differ by two;
therefore the parity of the total number of nontrivial odd cycles is
not determined by the score polynomial, even within one decoded word.
The two sides are distinct ordinary A000568 vertices since their path
counts differ. Conversely, for s>=d-1 distinct words give distinct
ordinary vertices by score. No converse merging or Hamilton-path
reversal is used; the physical pair is a single-arc edit.

## Exact replay

Python 3, standalone. It constructs ordinary arcs explicitly, reads
degrees, and tests both edit sides and the sharp all-word condition.

```python
seed = [[3,5,6,8],[0,4,5,6,8],[0,1,3,6],[1,4],[0,2,5,6,7,8],
        [2,3,6],[3],[0,1,2,3,5,6],[2,3,5,6,7]]
def score(d,s,W,side):
    m = 6+d+s
    arcs = [set(ns) for ns in seed]+[set() for _ in range(1+m)]
    if side:
        arcs[1].remove(0)
        arcs[0].add(1)
    arcs[9] = {2,3,5,6,7}
    for i in [0,1,4,8]:
        arcs[i].add(9)
    for j in range(m):
        v = 10+j
        A = 6<=j<6+d and ((W>>(d+5-j)) & 1)
        for u in [0,1,3,4,8]:
            if u==3 or (not A and u in [0,1]):
                arcs[v].add(u)
            else:
                arcs[u].add(v)
        arcs[v].update([9,7,5,2,6])
        arcs[v].update(range(v+1,10+m))
    return tuple(sorted(map(len,arcs)))

def at2(ds):
    return sum(1<<x for x in ds)

words = settings = duplicates = 0
for d in range(1,9):
    for s in range(d+2):
        ref = at2(score(d,s,0,0))
        seen = set()
        for W in range(1<<d):
            ds = score(d,s,W,0)
            delta = at2(ds)-ref
            if ds != score(d,s,W,1) or delta % 3:
                raise RuntimeError((d,s,W,"edit"))
            R = delta//(-3)
            if R != (W<<(s+6))-32*((1<<W.bit_count())-1):
                raise RuntimeError((d,s,W,"decoder"))
            duplicates += ds in seen
            seen.add(ds)
            words += 1
        if (len(seen)==1<<d) != (s>=d-1):
            raise RuntimeError((d,s,"guard"))
        settings += 1
print(words, settings, duplicates)  # 4606 52 769
```

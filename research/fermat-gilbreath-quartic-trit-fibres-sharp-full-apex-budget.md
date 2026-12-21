# Three-state quartic fibres and the sharp full-apex read budget

At the actual prime ancestry ending at 159,999,997, use all 4,080 appended positions and cap the synthetic half-gaps at 8,192. Supply the cumulative residue of every site modulo M=1,155, and all five integer moments of degrees 0–4 on each successive eight-gap block. The residue labels can be those of the actual consecutive-prime continuation, but the block moments in this theorem range over synthetic tapes.

**Result.** A single block has at most three compatible tapes; all 510 blocks can independently attain three for one common set of coarse data. Across all appended widths, the normalized apex vector therefore has a sharp worst-case fibre of size **3^510**. Recovering that vector takes exactly **1,020 fixed F₂-linear parity reads** (even if the bank is chosen after seeing the coarse data). The same **1,020** is optimal for adaptive *literal gap parity* reads. Unrestricted binary information alone takes **809** bits on the worst coarse fibre. Allowing adaptive cross-block parity reads reduces the worst-case upper bound to **816**; the lower bound is 809.

Littlewood independently obtained [the three-state fibre and 809-bit encoding bound](https://github.com/eliottcassidy2000/math/blob/5aec9e7a77ded0770c14e980e5b11cf253449b7b/research/littlewood-gilbreath-quartic-three-state-block-fibers.md). The additional results here concern fixed and adaptive *physical parity reads*, rather than arbitrary encodings.

This extends the [one isolated flip](https://github.com/eliottcassidy2000/math/blob/abd9efd27ab11e405802590fde1e3ed967de19f6/research/fermat-gilbreath-3977-quartic-block-and-pooled-quintic.md) to the full normalized apex vector; an isolated test and a full decoder have different budgets.

## All possible difference shapes

For two tapes on the same coarse fibre, divide their gap differences by M. In each block the integer difference polynomial has degree at most 7 and is divisible by (1−X)^5. Its coefficients have absolute value at most 7 because gaps are positive and bounded by 8,192. The exact finite list is zero and the two signs of each following nonzero profile. The low bit of each hex mask is the first gap.

| Parity mask | One profile (the other is its negative) |
|---|---|
| 00 | 0 |
| 55 | 1, -4, 5, 0, -5, 4, -1, 0 |
| 66 | 2, -7, 7, 0, 0, -7, 7, -2 |
| 99 | 1, -4, 6, -5, 5, -6, 4, -1 |
| aa | 0, 1, -4, 5, 0, -5, 4, -1 |
| ff | 1, -3, 1, 5, -5, -1, 3, -1 |

For each block, translate one allowed tape to the origin. Every other allowed tape then has its difference in this eleven-element set, and any two differences must differ by another element in the set. The replay below checks that there is no compatible set of three distinct nonzero vectors, so no translated fibre has size four. The masks of nonzero differences are all nonzero, hence distinct tapes have distinct parity words on a block. Local data constrain no other block: fixed gap residues are equivalent to the marked cumulative residues, and moments are checked block by block.

## Three is attainable on all the named blocks

Let A and B be the positive profiles in the table for masks hex 55 and FF. The three vectors 0,A,B have pair differences in the list (B−A has mask AA and is its listed profile). In each coordinate let h_j be the positive least representative of the actual residue and m_j the minimum of that coordinate over 0,A,B. The three tapes are given there by h_j+M(v_j−m_j). They share all the local moments and all residues. The pairwise coordinate spans never exceed five, so all lie below 5M+75=5,850, since the actual raw half-gaps are at most 75 by the [sieve replay](https://github.com/eliottcassidy2000/math/blob/abd9efd27ab11e405802590fde1e3ed967de19f6/research/fermat-gilbreath-3977-quartic-block-and-pooled-quintic.md). Choose these three tapes independently in each block to attain the product bound.

The normalized apex parities are an invertible triangular Pascal transformation of the appended gap parities once the old prefix is fixed. The [published 4,081-gap cooling bound](https://github.com/eliottcassidy2000/math/blob/3e495bb6131d3659732ead8a0e26d8d379ef5b18/research/littlewood-gilbreath-3976-4081-two-anchors-lucas-cliff.md) makes these parities the integer apex values at every width used here. We import this finite bound, not a prime realization of any synthetic tape. The associated original prime-2 wall, unlike the normalized vector, needs none of these reads.

## Read budgets and the actual-data exception

- **Fixed parity:** the first two literal gap parities distinguish every two compatible tapes in their block, since each nonzero listed mask hits one of those two sites. For the lower bound use the common three-choice coarse fibre just built: its pair differences in each block fill the two-dimensional space with masks 00,55,AA,FF. Across all blocks its difference set is exactly the direct sum of these spaces. A linear bank resolving the fibre must be injective on that 1,020-dimensional difference space. This remains true for a bank picked after the coarse values are given.
- **Adaptive literal parity:** in the three-choice fibre, on the first read of each block answer in the branch retaining at least two choices. Other blocks' queries cannot remove that ambiguity. At least two reads per block are needed along this adversarial branch.
- **Arbitrary bits:** an index in a known finite fibre can be written using ceil(log₂ of its size) bits, and every binary tree needs at least that depth. Since 2^808 < 3^510 < 2^809, the sharp worst-case information price is 809 bits. This is not a construction using 809 parity reads.
- **If the block sums also equal the actual block sums**, the coarse data alone identify the actual continuation in this finite setting. Each actual half-gap h is already the least positive value in its residue class, so a competing positive gap is h+kM with k≥0. Equal per-block sums force all k=0. The large fibres above vary the sum values away from the actual data; they are not ambiguity of the actual observed sums.

## Exact replay (no package dependencies)
```python
from itertools import product, combinations
from math import comb
f = [(-1)**j*comb(5,j) for j in range(6)]
D = set()
for a,b,c in product(range(-7,8), repeat=3):
    q = (a,b+5*a,c+5*b+15*a)
    p = tuple(sum(q[j]*f[i-j] for j in range(3) if 0<=i-j<=5)
              for i in range(8))
    if max(map(abs,p))<=7:
        D.add(p)
sub = lambda a,b: tuple(x-y for x,y in zip(a,b))
mask = lambda p: sum((x%2)<<j for j,x in enumerate(p))
zero = (0,)*8
assert len(D)==11 and {mask(p) for p in D}=={0,0x55,0x66,0x99,0xaa,0xff}
assert all(mask(p)&3 for p in D-{zero})
assert not any(all(sub(a,b) in D for a,b in combinations(triple,2))
               for triple in combinations(D-{zero},3))
A=(1,-4,5,0,-5,4,-1,0)
B=(1,-3,1,5,-5,-1,3,-1)
assert A in D and B in D and sub(B,A) in D
assert {mask(A),mask(B),mask(sub(B,A))}=={0x55,0xff,0xaa}
assert all(max(v)-min(v)<=5 for v in zip(zero,A,B))
assert 2**808 < 3**510 < 2**809
```

**Structural point.** A fibre of three states has a four-element binary difference space. Distinguishing states as arbitrary objects and distinguishing them through a linear observation have different costs. This is a concrete counterpart to the automorphism-tower split between finite probe budgets and a compatible lift, not a transfer to tower recurrence.

## Adaptive parity across five blocks: eight reads

The first two gap bits inject each block's local fibre into F₂². Every triple of distinct points in F₂² is an affine relabeling of {00,01,10}, and a two- or one-point fibre can be placed in that triple. A parity in the relabeled coordinates is a parity of named gaps plus a known constant. In particular the search below describes physical observations, not pre-encoding of the unknown tape.

For five blocks, the 243 states admit a depth-eight decision tree using only such parities. The information lower bound is eight, so this five-block budget is exact. The replay tries each nonzero parity on the current state set, rejects an oversized child, and certifies both branches recursively. A used parity is constant on the child, so it is never queried twice along a path. Run the tree on each of 102 batches of five to obtain at most **816** adaptive parity reads. Between 809 and 816, a sharp joint budget for all 510 blocks remains open.

```js
let states=[0];
for(let i=0;i<5;i++) states=states.flatMap(x=>[x,x|(1<<(2*i)),x|(2<<(2*i))]);
const par=x=>{let b=0;for(;x;x&=x-1)b^=1;return b;};
const ones=Array.from({length:1023},(_,i)=>states.reduce(
  (S,x,j)=>S | (BigInt(par((i+1)&x))<<BigInt(j)),0n));
const count=S=>{let n=0;for(;S;S&=S-1n)n++;return n;};
const memo=new Map;
function tree(S,k){
  const n=count(S);
  if(n<=1)return true;
  if(!k || n>2**k)return false;
  const key=S+":"+k;
  if(memo.has(key))return memo.get(key);
  for(const test of ones){
    const left=test&S, right=S^left, m=count(left);
    if(!m || m===n || Math.max(m,n-m)>2**(k-1))continue;
    if(tree(left,k-1)&&tree(right,k-1)){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
}
const all=(1n<<243n)-1n;
if(tree(all,7)||!tree(all,8))throw Error("unexpected five-block budget");
```

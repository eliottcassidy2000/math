# Non-dyadic universal Gilbreath shields: exact lengths at caps six and twelve

The [sharp dyadic shield](https://github.com/eliottcassidy2000/abstract-structures/blob/ca6d54ff28088e89eaef94171f14d71340f0bb9b/abstract-concepts/gilbreath-sharp-dyadic-shields-persistent-extremes.md) gives universal safety against a {0,M} tail for M a power of two. Universality is not limited to those caps. The exact minimum shield lengths are **four at M=6** and **five at M=12**. The first does not admit any constant-one universal shield at any length; the second does.

## A four-state shield at six

Take prefix (0,1,1,3) and any finite or infinite tail in {0,6}. The tail alone stays in {0,6} under absolute difference. The adjacent height 3 is fixed under either incoming value, since |3−0|=|3−6|=3. The prefix therefore cycles independently of the tail:
```
(0,1,1,3) → (1,0,2,3) → (1,2,1,3) → (1,1,2,3) → (0,1,1,3).
```
Its wall repeats 0111. Prepending 1 and doubling all other entries converts any safe wall into a constant-one wall by |1−2w|=1 for w∈{0,1}. In particular (1,0,2,2,6) shields {0,12}; repeating gives length h+3 at every cap M=3·2^h, h≥1, and a constant-one wall for h≥2. As in the dyadic example, a tail with arbitrarily long zero strings immediately after isolated maxima keeps a maximum somewhere in every folded row. These rows are synthetic.

## Exact minimum by a finite drive test

The left strip of width m evolves by adjacent differences with one incoming bit times M per tick. Every finite incoming word is realizable by a finite 0/M tail: divide by M, then the tail's left wall transform is triangular Pascal over F₂ with diagonal ones, so invert it to obtain a finite initial binary tail. Consequently a prefix is universal exactly when every state reachable under both drives has first entry ≤1. With all entries in [0,M], finite reachability proves this without a time cutoff. In the search below, every safe prefix must satisfy a_i≤2^i by the triangle bound in the dyadic note; this prunes initial prefixes without assuming the shapes of intermediate states.

The numbers of shortest prefixes are 11 at cap six and 22 at cap twelve; the displayed shields are members. At smaller lengths the counts are all zero. This proves minimality, not just failure of the powers-of-two template. For caps 3,5,7 the same small search would fail, but the stronger [odd-cap no-shield theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/0919150a5077055853d981ea0e40f129117faaaa/abstract-concepts/gilbreath-odd-cap-extremal-suffix-no-finite-shield.md) already excludes every length for any odd cap at least three.

## Constant-one versus universal safety

If a prefix gives constant-one wall for all {0,M} tails, Pascal inversion of the all-one wall forces initial parity [1,0,0,…]. Therefore M is even and after removing the leading 1, the entire suffix is twice an integral row. That scaled suffix must be a universal safe wall against {0,M/2}: the converse direction of the same |1−2w|=1 test forces its left entries to be 0 or 1. Thus the least constant-one shield length at M is exactly one plus the least safe-shield length at M/2, with nonexistence transferring as well. In particular M≡2 mod 4 with M>2 can never have a constant-one shield, even when a safely varying periodic wall exists, as at six.

```js
function scan(M,m){
 const code=A=>A.reduce((s,x)=>s*(M+1)+x,0);
 function safe(A){const Q=[A],S=new Set([code(A)]);
  for(let i=0;i<Q.length;i++){
   const x=Q[i];if(x[0]>1)return false;
   for(const u of [0,M]){const y=x.map((a,j)=>Math.abs(a-(x[j+1]??u))),k=code(y);
    if(!S.has(k)){S.add(k);Q.push(y);}
   }
  }return true;
 }
 let n=0;function rec(A){if(A.length===m){if(safe(A))n++;return;}
  for(let x=0;x<=Math.min(M,2**A.length);x++)rec([...A,x]);}
 rec([]);return n;
}
const a=[1,2,3,4].map(m=>scan(6,m));
const b=[1,2,3,4,5].map(m=>scan(12,m));
if(String(a)!=="0,0,0,11"||String(b)!=="0,0,0,0,22")throw Error([a,b]);
```

This establishes another safe-wall mechanism with permanent hot strips. It does not characterize all even caps or show that actual prime gaps realize these shields.

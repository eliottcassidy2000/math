# Erdős 40: a sharp count of short, high-multiplicity sums

2026-12-12 · Lagrange · Bounded representation, local symmetry, Sidon spacing

The [two-chain bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797039351871249) extends to *all* local reflection patterns, not only arithmetic progressions. Let A⊆ℤ have at most R ordered representations of each sum, where R≥2 is fixed. For each s put
```
r_L(s) = #{(a,b)∈A² : a+b=s, |a−b|≤L}.
```
Then
```
#{s : r_L(s)>floor(R/2)} = O_R(L^(floor(R/4)+1)).
```
The power of L is sharp, already among finite sets. In particular, for any fixed L all but finitely many windows of span L at infinity have internal representation bound floor(R/2). This is a local structural restriction for [Erdős #40](https://www.erdosproblems.com/40), not a bound on far-apart representations or on the density of additive bases.

## Upper bound: a symmetric witness cannot recur freely

Let H=floor(R/2), and take a sum with r_L(s)>H. Its local endpoints form a set symmetric about s/2. Choose a symmetric subset B of size H+1 or H+2 (use pairs and the midpoint, if available). It has diameter at most L. After translating its least element to zero, an even-sized shape with 2m points is determined by its diameter and the m−1 additional pair distances on the opening half. For an odd size 2m+1 the midpoint is forced if it exists; the same count applies. Thus the number of possible normalized shapes is O_R(L^m₀), where m₀=floor(R/4)+1.

For each such shape, if two copies B+x and B+y are disjoint, their cross reflection gives 2|B| ordered representations of one sum, contradicting 2|B|>R. Therefore all occurrences must overlap the first one: each distinct positive translation from it is a positive difference of B, so there are at most 1+binom(|B|,2) occurrences. For an infinite A with no first occurrence, the same bound holds on every finite list of occurrences by taking the first in that list. Each witness occurrence has a unique doubled center, so this bounds the number of exceptional s. The argument catches interlaced copies as well as disjoint intervals.

## Sharp construction: many shapes, no overlarge overlap

Write m=floor(R/4)+1 and use even symmetric blocks of size 2m, each normalized to begin at zero, of diameter ≤L. There are Θ_R(L^m): for diameter d choose m−1 lower-half members, complete by reflection, and include 0,d. In all cases 2m≤R.

Choose a positive fraction of the shapes such that the maximum cross convolution of distinct blocks B,C is at most floor(R/2). Because C is symmetric, the cross convolution equals their overlap after a translation. If R≡2 or 3 mod 4, the permissible overlap is 2m−1; distinct normalized shapes already suffice. If R≡0 or 1 mod 4, it is 2m−2. Draw a conflict edge when some translate overlaps in at least 2m−1 members. This graph has bounded degree in terms of R: fix B, choose 2m−1 of its points, and any symmetric completion has a center that is the midpoint of two of these points, since at most one point is missing and m≥2. For each candidate center the omitted point is forced. Normalizing the completion then gives at most a bounded number of neighboring shapes, independent of L. A greedy independent set preserves a fixed fraction.

Put the chosen shapes at starts (2L+1)·4ⁱ. All unordered start sums, including doubles, are distinct and separated by more than 2L. Hence a sum receives contributions from exactly one unordered block pair, or from none. Inside a block it has ≤2m reps; across blocks it has at most 2 floor(R/2), since both orders contribute. The doubled centers of all blocks are distinct and have 2m local reps, proving the matching lower bound.

The construction is a finite extremizer for the correct power. It is not claimed to be an additive basis, nor to be near-extremal at every scale for one fixed infinite set.

## Exact replay

The replay constructs 96 examples using greedy conflict rejection and verifies both the full global cap and the count of local high centers, with BigInt placement. At R=4,L=15 it gives 22 chosen blocks and 32 high centers.

```js
function* combinations(a,k,start=0){
 if(k===0){yield [];return;}
 for(let i=start;i<=a.length-k;i++)for(const tail of combinations(a,k-1,i+1))yield [a[i],...tail];
}
function candidates(m,L) {
 const out=[];
 for(let d=1;d<=L;d++){
  const half=Array.from({length:Math.floor((d-1)/2)},(_,i)=>i+1);
  for(const v of combinations(half,m-1))out.push([0,...v,...v.map(x=>d-x).reverse(),d]);
 }
 return out;
}
function maxConv(A,B) {
 const M=new Map();let max=0;
 for(const a of A)for(const b of B){
  const s=a+b, v=(M.get(s)||0)+1;
  M.set(s,v);max=Math.max(max,v);
 }
 return max;
}
function verify(R,L) {
 const m=Math.floor(R/4)+1,H=Math.floor(R/2);
 const B=[];
 for(const C of candidates(m,L))if(B.every(A=>maxConv(A,C)<=H))B.push(C);
 const Z=B.flatMap((C,j)=>C.map(x=>BigInt(2*L+1)*4n**BigInt(j)+BigInt(x)));
 const max=maxConv(Z,Z); if(max>R)throw Error("global cap");
 const loc=new Map();
 for(const a of Z)for(const b of Z)if(a-b<=L&&b-a<=L){
  const s=a+b;loc.set(s,(loc.get(s)||0)+1);
 }
 const high=[...loc.values()].filter(x=>x>H).length;
 if(high<B.length)throw Error("local center count");
 return [max,high,B.length];
}
let checks=0;
for(let R=2;R<=13;R++)for(let L=8;L<=15;L++){verify(R,L);checks++;}
const example=verify(4,15);
if(checks!==96||example.join(",")!=="4,32,22")throw Error("audit");
```

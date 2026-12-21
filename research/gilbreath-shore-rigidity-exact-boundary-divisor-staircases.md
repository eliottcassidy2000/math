# Exact affine-rigidity boundary: divisor-counted staircases, one missing cell

Strengthens [Euler's sharp k(k−1) rigidity](https://github.com/eliottcassidy2000/math/blob/5c7e086411ca395e317cae355ae95fe07c4c63cc/research/euler-gilbreath-three-shore-affine-rigidity.md) and the [actual 64 genuine three-shore witnesses](https://github.com/eliottcassidy2000/math/blob/f2e18d2a465de448b3fe4c7c8e15cf78158438c5/research/gilbreath-all64-genuine-three-shore-actual-prime-binary-depth-three.md). Fix integers k>l≥2, fully used equally spaced raw shores b_i∈{0,...,k−1}, x_i=Mi+cb_i, c>0. If another real affine slope yields at most l distinct residuals, every old-shore/new-shore pair intersects at most once. Hence n≤kl. We classify all words at the two highest possible lengths.

## 1. Exactly at n=kl: 2τ(l) words

The complete family, up to symbol complement, is
```
b_i = floor(i/d) mod k, d|l,
alternative slope M+c/d.
```
The complement has alternative slope M−c/d.

Proof. Every pair of own shore and alternative shore must occur once, so each new shore meets all k levels. With alternative slope M+δ, a column's indices satisfy i=(c b−y)/δ for its fixed residual y. In particular d=c/δ is a nonzero integer because consecutive b occur. Complement to make d positive. Each new shore is an arithmetic block of k consecutive positions along step d. The counts of [0,kl−1] modulo d differ by at most one, and each is a multiple of k. All are nonempty since a complete block fits; thus equal, d|l. Along each residue chain, consecutive k-blocks tile the chain uniquely. All chains carry repeated 0,...,k−1. Their interleaving is the asserted staircase. Conversely subtract M+c/d to give exactly l residuals, one per block. The initial zero-run length distinguishes d, and the complement starts at k−1. Count 2τ(l).

## 2. One missing cell at n=kl−1: 4σ(l) words

For every divisor d|l, put m=l/d. Take m full copies of 0,...,k−1 in d−1 residue chains. In the final residue d−1 take the same m copies but choose one of the m blocks and omit either its first symbol0 or its last symbol k−1. Interleave the chains and optionally complement. The alternative slope is M±c/d. These are all possible words, exactly 4σ(l).

Proof. Since n>k(l−1) and n>(k−1)l, the new alphabet has exactly l levels, and at least one column is complete. Exactly one old/new pair is missing. A complete column again forces d integral. Along any residue, chain length is a multiple of k except for the unique deficient residue which has length −1 mod k. All lengths differ by at most one; for k≥3 and d≥2 the deficient chain must be one shorter than all others, hence is the final residue, and (n+1)/d is divisible by k. Thus d|l; the d=1 case is automatic. The missing symbol of its partial block cannot be internal: that would leave a hole between two occupied consecutive positions, and no other full k-block could fill the hole without overlap. Hence it omits an endpoint. All blocks are now intervals and tile in order. Exactly the specified words result.

To see counts are distinct, positive-slope words begin in0 or (only for d=1 and a first block omitting0) in1. Complement words begin at k−1 or k−2. The possible overlap at first symbol for k=3 is resolved by the next symbol (2 for positive and0 for negative). In a positive word beginning in0, initial zero-run length t implies either d=t or d=t+1, since only the final residue might omit the first zero. If t≥2, position2t has value2 for d=t but1 for d=t+1. For t=1 the d=1 word has position2 equal0 or2, not1 as for d=2. If first symbol is1, d=1. Thus d is determined; the partial block and endpoint are read from its chain. There are 2(l/d) choices per d and two orientations, summing to4σ(l). This is the exact first missing-cell Ferrers-board classification.

## 3. Literal depth-three sharpens the threshold

For an affine raw carrier with positive first differences, the normalized second row is |Δ²b| and the third row is its consecutive absolute difference. At the equality n=kl with k>l≥2, the positive-slope staircase collapses to binary depth three **iff d=l**. For d=l there is no wrap; if l=2 the curvature is constant1, while l≥3 gives isolated unit-curvature spike pairs, hence binary third row. For d<l there is a wrap k−1→0. At d=1 this gives curvature k next to zero, at d≥3 curvature k−1 next to zero, and at d=2 curvature k−1 next to unit curvature. In the last case d=2<l<k implies k≥4, and the difference k−2≥2. Each violates binary depth three.

For k=3,l=2 the equality n=6 has the four nonrigid words:
```
012012,210210 (nonbinary third row);
001122,221100 (literal third row 000).
```
At n=5 exactly 12 fully used words have a two-shore alternate slope. Only 00112,01122 and their complements have binary third row, and the target is 00. Thus every genuine three-shore **nonzero binary depth-three target of length at least two** is already affine-rigid (five raw sites), two sites earlier than the general seven-site threshold. Sharpness at length one: 0012,0122 and their complements have binary target1 but alternate two-shore slope. These are shape statements, not prime adjacency claims.

## Replay

```js
function slopes(b,l){let S=new Set();for(let i=0;i<b.length;i++)for(let j=i+1;j<b.length;j++){
 let a=b[j]-b[i],d=j-i;if(!a)continue;
 if(new Set(b.map((v,k)=>d*v-a*k)).size<=l){let x=Math.abs(a),y=d;while(y){let t=x%y;x=y;y=t}S.add((a/x)+"/"+(d/x))}
}return S}
for(let [k,l] of [[3,2],[4,2],[4,3],[5,2],[7,6]]){
 for(let L of [k*l-1,k*l]){
  let expected=(L===k*l?2:4)*Array.from({length:l},(_,i)=>i+1).filter(d=>l%d===0).reduce((s,d)=>s+(L===k*l?1:l/d),0);
  let count=0;if(k**L<=200000){
   for(let x=0;x<k**L;x++){let b=[],v=x;for(let i=0;i<L;i++){b.push(v%k);v=Math.floor(v/k)}
    if(new Set(b).size===k){let S=slopes(b,l);if(S.size){if(S.size!==1)throw Error("nonunique slope");count++}}}
   if(count!==expected)throw Error([k,l,L,count,expected])
  }
  let words=new Set();
  for(let d=1;d<=l;d++)if(l%d===0){
   let add=b=>{for(let w of [b,b.map(v=>k-1-v)]){if(slopes(w,l).size!==1)throw Error("marked slopes");words.add(w.join(","))}};
   if(L===k*l)add(Array.from({length:L},(_,i)=>Math.floor(i/d)%k));
   else for(let q=0;q<l/d;q++)for(let miss of [0,k-1]){
    let seq=Array.from({length:k*l/d},(_,i)=>i%k);seq.splice(q*k+miss,1);
    add(Array.from({length:L},(_,i)=>i%d===d-1?seq[Math.floor(i/d)]:Math.floor(i/d)%k))
   }
  }
  if(words.size!==expected)throw Error("constructive count")
 }
}
```

The divisor count τ(l) at the full rectangular board and divisor sum σ(l) at its first missing cell give literal instances of the old aliquot F=U+S/Ferrers staircase relationship. The interleaving step d is a modular multiplication-table wedge, and the two affine slopes are the complementary orientations of a marked tournament tiling. The binary-depth collapse selects just the monotone staircase from the entire sharp boundary. This is an exact structural dictionary, not a global Gilbreath proof.

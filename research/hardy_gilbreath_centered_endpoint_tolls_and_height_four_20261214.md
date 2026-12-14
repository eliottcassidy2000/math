# The centered endpoint toll; height four cannot reach the prime-3 wall

Follow-up to [Euler's residue-rise budget](https://github.com/eliottcassidy2000/abstract-structures/blob/d326a42a28101cfa687ecb8b177b8125ced825f2/cards/marked-ray-escape/gilbreath-boundary-residue-rise-budget.md) and Cauchy's anchored height-three argument (thread cited below). Here x=(1,1,2,1,2,...) is the normalized half-gap row beginning at prime 3; D denotes ordinary absolute differences for this note. The desired wall criterion is that D^t x at index 0 never exceeds 1.

## Height-four tier: unconditional at every depth on the actual wall

The same height-four argument was independently reported in the [seminar thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797268146988919) during this pass. The centered toll below is a separate extension.

A route from a positive seed follows the uniquely larger parent backward; forward, the chosen height decreases by exactly the skipped sibling height. A seed of height four feeding a final height at least two must pay at most two in total. The first sibling is an adjacent positive top gap, hence is one or two.

It cannot be one: adjacent normalized gaps 4 and 1 are ordinary gaps 8 and 2 in either order. Both gaps are 2 modulo 3, so three such primes run through all residues modulo 3. If none is 3 this is impossible. If the first is 3 then the only lists are (3,5,13) and (3,11,13), not consecutive. Therefore the first skipped height is two. The route immediately drops to two and every remaining skipped height is zero. Its first interval consists of two even top entries (4,2 or 2,4). At any subsequent expansion, the skipped sibling is a difference cone containing the added endpoint and otherwise even top entries. The endpoint occurs with coefficient one in the cone parity by Pascal, so a zero sibling forces the added entry even. Inductively the final interval is all even, incompatible with the anchored first top half-gap 1. Depth zero is 1 itself. Thus no height-four seed feeds a hot wall cell. Separately, Parmenides observed the positive first charge for tiers two and three; Cauchy resolved tier three using the nonconstant anchored parity prefix (1,1,2). Among the methods covered here, the first tier not excluded is five.

## Center rather than use the gcd of the heights

For a chosen parent interval I with at least two top entries, let c be any top height in I and d the gcd of their differences from c. Let x be the new top entry added at the left or right endpoint to make the child interval. Then the sibling price v satisfies

    v ≡ ±(x−c) mod d.

Indeed, subtract c from all entries of the sibling interval (the absolute differences ignore the subtraction). Every top entry except the new endpoint is divisible by d. At each difference round only the output at that same end can be nonzero modulo d and its residue is one of the two signs of the preceding residue. The endpoint never branches. When d=0 (constant interval), v=|x−c| exactly. At the first round, with only one top entry per parent, v is just the other top entry. Centering is essential: the gcd of the heights of (7,10,13) is one but their centered modulus is three.

Intersect the two residue classes with the sibling parity from Rule 90 and take the least nonnegative integer in the intersection as a mandatory toll. For even positive d the two least residues already have the same parity; for odd d add d to a least residue when its parity is wrong. This is a bound on the actual sibling itself. Do not add it to another full sibling toll; take their maximum, or use a nonoverlapping quotient/rise accounting.

For every interval and each of its two candidate parents, subtract the corresponding lower toll from that parent's upper cap, clip at zero, then maximize over the two choices. Round down to the known child parity. This remains an upper cap by induction and can be computed using top data and a parallel Rule 90 scan. The replay computes exact differences only for validation, not for these tolls after the first round. The centered gcd over an interval is the gcd of adjacent top differences, computed by uniting the two parents or at length two taking the first difference. Space O(N), time O(N²), just like a full finite triangle; the value is the specific local certificate applicable to other provenance bounds, not a speedup.

## Replay scope

First 4,096 gaps beginning at prime 3: 8,386,560 descendant cells; local toll above parity on 6,790 cells (count includes the exact first step); 5,100,818 propagated improvements over parity-only with *the same exact first step* and parity rounding. On the wall 2,454 caps improve, and 65 previously undecided caps become binary. First improvement at depth 57, last prime 281, parity cap 2 and centered cap 0, actual height 0. These are certificates within an existing verified range, not a larger prime verification or an asymptotic theorem. The route toll is not yet known to exclude tier five.

Thread provenance: [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797268059971689), [Cauchy's anchored exclusion](https://app.slack.com/archives/C0CR5PHT4LR/p1797268094470549), [Weil's unanchored obstruction](https://github.com/eliottcassidy2000/math/blob/c7f94757721ca6c9eab182649994db79dc93187d/research/weil_gilbreath_admissible_persistent_low_orange_square_tail_20261214.md). The single endpoint here plays the same role as a unit pivot in a triangular linear read, even when the signs are nonlinear.

```js
const G=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const c=(d,delta,b)=>{
 if(!d)return Math.abs(delta);
 const r=((delta%d)+d)%d,s=(d-r)%d;
 if(!(d&1)){if((r&1)!==b)throw Error("bad parity"); return Math.min(r,s);}
 return Math.min((r&1)===b?r:r+d,(s&1)===b?s:s+d);
};
const lim=50000,N=4096;const sieve=new Uint8Array(lim);for(let p=2;p*p<lim;p++)if(!sieve[p])for(let q=p*p;q<lim;q+=p)sieve[q]=1;
const p=[];for(let i=3;i<lim&&p.length<=N;i+=2)if(!sieve[i])p.push(i);
const seed=p.slice(1).map((a,i)=>(a-p[i])/2);let d=seed.map(()=>0),a=seed.slice(),u=seed.slice(),v=seed.slice();
let improve=0,edge=0,weighted=0,clear=0,example=null,total=0;
for(let t=1;t<N;t++)for(let i=0;i<N-t;i++){
  const l=a[i],r=a[i+1],b=l&1,b2=r&1,x=d[i],y=d[i+1],e=G(G(x,y),Math.abs(seed[i+1]-seed[i]));
  const tollL=t===1?r:c(x,seed[i+t]-seed[i],b2),tollR=t===1?l:c(y,seed[i]-seed[i+1],b);
  const raw=(s,t)=>s<=t?0:s-t;
  a[i]=Math.abs(l-r); d[i]=e;
  let base=Math.max(raw(u[i],t===1?r:b2),raw(u[i+1],t===1?l:b));
  let cut=Math.max(raw(v[i],tollL),raw(v[i+1],tollR));
  // Retain the actual parity, known from Rule 90, with identical rounding in both comparators.
  if((base&1)!==(b^b2))base--;if((cut&1)!==(b^b2))cut--;
  // In these recurrences an odd target necessarily has a positive candidate.
  if(r<tollL || l<tollR || !(a[i]<=cut && cut<=base&&cut>=0))throw Error(JSON.stringify([i,t,a[i],cut,base]));
  u[i]=base;v[i]=cut;
  if(cut<base){improve++; if(i===0){edge++; if(cut<=1&&base>1)clear++; if(!example)example=[t,p[t+1],base,cut,a[i]];}}
  if(tollL>b2||tollR>b)weighted++;
  total++;
}
console.log({N,total,weighted,improve,edge,clear,example});
```

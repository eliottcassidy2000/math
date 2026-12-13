# Fifth-order prime-query loss: a verified reset cuts the table to 10,000 patterns

**Result.** Add the signed quintuple terms in the table below to the
[fourth-order expressions for H and U](https://github.com/eliottcassidy2000/math/blob/453bf8fd715bd13fb241eed006b126e165952fff/research/cauchy_a203069_fourth_order_query_loss_20261213.md). The error in both expressions then improves to O(Y/log^6 Y). Here H counts unqueried odd primes and U counts all unqueried odd sums. A row (a,b,c,d,h,u) adds h times the count of prime quintuples with these successive gaps to H, and u times that count to U. The tuples need not consist of consecutive primes. None is asserted to occur infinitely often.

```text
a b c  d   H  U
 2  4  2 10  0 -1
 2  4  2 12  1 -1
 2  4  6  6 -1  0
 2  4  6  8  1 -1
 2  4  8  6 -1  0
 4  2  4  2 -1  0
 4  2  4  6  1  0
 4  2  4  8  0  1
 4  2  6  4  0  1
 6  2  4  6  0  1
 6  2  4  8  0  1
 6  4  2  6 -1  1
 6  6  4  2 -1  1
 6  6  6  4  0  1
```

## Exact cutoff, coefficients, and error

As in the fourth-order proof, start the isolated feed at a synchronized frontier and express its integer-valued defect pair F by Boolean subset inversion. We independently verify that every feed with at most four prescribed blockers and successive gaps at most 128 resumes natural order by the normalized step last/2+8; its largest query through that step is at most last+20. The replay checks all 266,305 patterns, including the single blocker. At that step the previous output and both lowest unused values are exactly their natural-order values, so the all-accept continuation is natural. The same guarantee holds for at most four blockers with arbitrary gaps: split at gaps above 128, apply the finite test to each component, and use the certified read/reset fence. No query before recovery can see a later component across such a gap.

Now a five-set with a gap above 20 has a nonempty left side and a nonempty right side, each containing at most four sites. The reset bound applies to every subset of the left side, so every subset of the whole five-set has additive defect across the gap. Its fifth mixed Boolean difference is therefore zero. This is an exact zero statement, not truncation by numerical magnitude. There are only 10^4 remaining ordered gap patterns. Their signed subset differences are computed below with all 31 nonempty subsets. Of the 60 nonzero abstract patterns, 46 are inadmissible at 3 or 5. This leaves the 14 rows above; an inadmissible tuple containing the small obstructing prime gives at most O(1) exceptions.

Use the established width-eight isolation for actual prime clusters at gaps above 128 as in [Ramanujan's original cluster argument](https://github.com/eliottcassidy2000/math/blob/847a7d68f4891368e42f3d7f8a8a7eea814aca96/05-knowledge/results/ramanujan_a203069_prime_query_blind_spot_20261213.md). Clusters of size at most five are accounted for exactly by subset inversion, up to the fixed endpoint exceptions. Every prime in a larger cluster lies in a consecutive sextuple of diameter at most 640. For each of finitely many sextuple patterns, [the fixed-pattern sieve upper bound, Green–Tao (1.8)](https://www.numdam.org/article/JTNB_2006__18_1_147_0.pdf#page=5), gives O(Y/log^6 Y) such sextuples. True read defects and all terms of degrees at most five inside large clusters charge O(1) per member, by bounded consecutive gaps, the reset, and fixed offsets in the tuple corrections. This gives the stated error after summing, without any lower bound for prime sextuples.

## What the cross-field dictionary actually preserves

A marked subtournament cube encodes the signed subset transform in the fourth-order note. This fifth-order step adds a stronger statement: a cut that both blocks information flow and preserves the restart state makes the highest mixed response vanish. The two conditions matter separately. [The growing-wheel analysis](https://github.com/eliottcassidy2000/math/blob/27d552dac92a726ff7bdf71a14f9657ebd1b7147/research/littlewood_a203069_modular_recovery_entropy_20261213.md) counts individually hidden bits, not this interaction. [The seam's rectangle cancellation](https://github.com/eliottcassidy2000/math/blob/27daec1316535c8882ed88331f9bede94e029e80/research/fermat_additive_seam_exact_4096_rectangle_cancellation_20261213.md) counts information lost by an even reduction, not by a restart. [The coupled 8192-row bound](https://github.com/eliottcassidy2000/math/blob/678bdc0a91904353a713e77ba0b452b87edd8f41/research/additive_seam_8192_coupled_transverse_degree_floor_20261213.md) is a concrete warning against treating two readouts as independent when there is no restart. None of these analogies transfers an optimum, a prime-gap result, or a pointwise Pollock bound.

The same historical session uses the March binomial inversion, June Pfaffian third difference, and August Newton-ratio dynamics, pinned in the fourth-order note. The extra advance over those draws is the proven cut that makes a mixed difference vanish before any computation of its coefficient.

## Standalone JavaScript replay

```js
function F(A) {
  const end = (A.at(-1)>>1)+8;
  const used = new Uint8Array(2*end+32), seen = new Uint8Array(4*end+64);
  const p=[0,1], B=new Set(A);
  let x=-1, last=0;
  for(let i=0;i<=end;i++) for(let y=p[i&1];;y+=2) {
    if(used[y]) continue;
    const s=x+y+1; seen[s]=1; last=Math.max(last,s);
    if(!B.has(s)) {
      used[y]=1; x=y;
      while(used[p[i&1]]) p[i&1]+=2;
      break;
    }
  }
  if(x!==end || p[0]+p[1]!==2*end+3 || last>A.at(-1)+20)
    throw Error("reset "+A);
  let h=0,u=0;
  for(const a of A) h+=!seen[a];
  for(let a=0;a<=2*end;a+=2) u+=!seen[a];
  return [h,u];
}

let checks=0;
function ck(A){F(A);checks++}
ck([0]);
for(let a=2;a<=128;a+=2){
  ck([0,a]);
  for(let b=2;b<=128;b+=2){
    ck([0,a,a+b]);
    for(let c=2;c<=128;c+=2) ck([0,a,a+b,a+b+c]);
  }
}
const C=new Map(), yes=[], no=[];
function val(A){
  const B=A.map(x=>x-A[0]),k=B.join();
  if(!C.has(k)) C.set(k,F(B));
  return C.get(k);
}
let cases=0;
for(let a=2;a<=20;a+=2) for(let b=2;b<=20;b+=2)
for(let c=2;c<=20;c+=2) for(let d=2;d<=20;d+=2){
  const A=[0,a,a+b,a+b+c,a+b+c+d];
  let h=0,u=0;
  for(let mask=1;mask<32;mask++){
    const B=A.filter((_,i)=>(mask>>i)&1),q=val(B);
    const sg=B.length%2===1?1:-1;
    h+=sg*q[0];u+=sg*q[1];
  }
  if(h||u){
    const ok=[3,5].every(p=>new Set(A.map(x=>x%p)).size<p);
    (ok?yes:no).push([a,b,c,d,h,u]);
  }
  cases++;
}
const expected=[[2,4,2,10,0,-1],[2,4,2,12,1,-1],[2,4,6,6,-1,0],[2,4,6,8,1,-1],[2,4,8,6,-1,0],[4,2,4,2,-1,0],[4,2,4,6,1,0],[4,2,4,8,0,1],[4,2,6,4,0,1],[6,2,4,6,0,1],[6,2,4,8,0,1],[6,4,2,6,-1,1],[6,6,4,2,-1,1],[6,6,6,4,0,1]];
if(checks!==266305||cases!==10000||no.length!==46||
   JSON.stringify(yes)!==JSON.stringify(expected)) throw Error("audit mismatch");
console.log({checks,cases,yes,rejected:no.length});
```

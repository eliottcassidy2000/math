# Exact cap-two handoff distribution conditional on any parity tape

The [parity obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/b45316a308cef44a7c8dc324b06c85a3fd59d8c1/abstract-concepts/gilbreath-parity-only-odd-even-extinction-prime-tape.md) shows that the genuine prime half-gap parity tape does not force a cap drop for synthetic heights. Here is the full finite distribution, not just the worst case.

Take a **fixed** finite parity tape, with zero-run lengths L_0,L_1,..., including a possibly empty leading zero run L_0. At each even position independently choose height 0 or 2 with probability 1/2, and at each odd position fix height 1. Let T be the first depth whose entire row is binary (allow the empty row). Put W_D equal to the number of all-zero windows of length D+1 in the parity tape. Then
```
Pr(T≤D | tape) = 2^(−W_D),   W_D = sum_i max(0,L_i−D).
```
The number of compatible rows satisfying the deadline is exactly 2^(sum_i min(D,L_i)). In the same model, if S is the event that the left wall never exceeds one,
```
Pr(S and T≤D | tape) = 2^(−L_0−sum_(i>0) max(0,L_i−D)).
```
This includes the all-even tape by treating it as one run.

**Proof.** An occurrence of height 2 at depth D requires an all-extreme window, hence it lies inside one zero run. The 0/2 mask in each run follows binary differences after dividing by two. The first-column Pascal read is invertible, and its last max(0,L−D) coordinates must all vanish for the depth-D row to be zero. Each run therefore contributes an independent subspace of dimension min(D,L). Equivalently each all-zero window contributes one independent linear constraint: eliminate the variables at its right endpoint in increasing order (the two extreme binomial coefficients are always one). The codebook factorizes across runs, giving the first identity. The [cap-two first-nonzero criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/85af5143eeb0ac969faeb7dcbcdf0d569fa83c76/abstract-concepts/gilbreath-ternary-first-nonzero-wall-certificate.md) says precisely that a nonzero initial 2 before the first 1 breaks safety, and that any tape starting with first nonzero 1 is safe. So the leading run must instead be all zero. If no 1 is present this is still the exact criterion.

**Prime parity, synthetic heights.** Sieving the first 1,048,576 actual half-gap parities from prime 3 to prime 16,290,089 gives 458,669 even entries, a longest zero run of 15, two runs of 14, and two of 13. The leading parity is odd. Thus at deadline 13, 14, 15 the respective synthetic safety-and-handoff probabilities are exactly **1/16, 1/2, and 1**. One may read them entirely from parity because the heights here are chosen by the model, **not** taken from the actual primes. The real depth-140 cap-three strip studied in the [separate actual-prime replay](https://github.com/eliottcassidy2000/math/blob/4fe69430fc5aee8bdca41ed50821451c19f2feb2/research/hardy-gilbreath-cap-two-extreme-run-minimum-weight.md) is a different experiment. On an infinite parity tape with unbounded zero runs, W_D tends to infinity for every fixed D; hence almost surely there is no finite handoff in this synthetic model. If the first parity is odd this remains true even though the wall is safe for every compatible cap-two row.

The exact statistic is a **window count**, not the longest run alone: the longest run fixes the latest possible handoff; the number of enabled windows fixes the distribution. This contrasts with the [odd-cap extreme run test](https://github.com/eliottcassidy2000/abstract-structures/blob/9b3d91b2923292b9f7acb075e228697e63c05843/abstract-concepts/gilbreath-cap-three-all-depth-extreme-run-theorem.md), where the enabled windows are gated by Pascal parity and complete extreme marking, not independent linear equations. Neither model proves Gilbreath for the actual prime heights.

```js
const runs=x=>{
 let R=[],L=0;for(const v of x){if(v){R.push(L);L=0;}else L++;}
 R.push(L);return R;
};
const test=(x,H)=>{
 let z=x.filter(v=>!v).length,total=0,safe=0;
 for(let b=0;b<1<<z;b++){
  let k=0,a=x.map(v=>v?1:2*(b>>k++&1));
  let peak=true;
  for(let d=0;;d++){
   if(a[0]===2)peak=false;
   if(d===H&&!a.includes(2)){total++;if(peak)safe++;break;}
   if(!a.length||d===H)break;
   a=a.slice(1).map((v,j)=>Math.abs(v-a[j]));
  }
 }
 const R=runs(x);
 const A=R.reduce((s,v)=>s+Math.min(v,H),0),B=R.slice(1).reduce((s,v)=>s+Math.min(v,H),0);
 if(total!==2**A||safe!==2**B)throw Error([x,H,total,safe,A,B]);
};
for(let n=1;n<=7;n++)for(let j=0;j<1<<n;j++){
 const x=Array.from({length:n},(_,i)=>j>>i&1);
 for(let H=0;H<=n;H++)test(x,H);
}

```

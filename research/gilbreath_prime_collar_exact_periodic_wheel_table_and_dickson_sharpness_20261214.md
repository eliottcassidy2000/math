# Exact short-gap collar wheel limits and a conditional converse

The [rank-displacement collar lemma](https://github.com/eliottcassidy2000/math/blob/07e815d9a1caa1c6aa0e90b731dc4445ea098358/research/gilbreath_terminal_prime_collar_rank_skip_wheel_bound_20261214.md) says a genuine final run aligned at lag h modulo 8 has an exactly h-periodic gap word wherever all its gaps are ≤8. The [deletion-cost argument](https://github.com/eliottcassidy2000/math/blob/76b92a426d70a54219fea5d39005f8b05ce13118/research/gilbreath_prime_deletion_cost_barrier_and_exact_minimum_21_20261214.md) asks how many omissions leave such a genuine run. The new result prices the local collar more narrowly, by keeping every residue of the period instead of only the least prime missing its total.

If h=1,…,10 and a local aligned collar lies above 59 with every gap at most 8, its length is at most the following **exact admissible maximum**. The fourth column is the number of maximizing ordered period words, not of primes or Hamilton paths. At h=7 the wheel maximum decreases even though the displacement grows.

| h | Maximal admissible labels | Longest observed through 9,999,991 | Maximizing words |
|---:|---:|---:|---:|
| 1 | 2 | 2 | 1 |
| 2 | 4 | 4 | 1 |
| 3 | 6 | 5 | 1 |
| 4 | 11 | 7 | 2 |
| 5 | 11 | 6 | 2 |
| 6 | 11 | 5 | 2 |
| 7 | 10 | 6 | 2 |
| 8 | 12 | 6 | 10 |
| 9 | 14 | 6 | 4 |
| 10 | 15 | 6 | 2 |

For example the order-4 maximizing words are (4,6,8,6) and (6,4,6,8), totaling 24. The observed h=4 length-seven window runs from 14713 to 14747. The gap between 7 and 11 is a difference between a finite prime observation and an admissible bound, not an infinite exclusion.

## Exact wheel computation, and a displacement-independent cap

For a collar longer than h labels, let a be its first h gaps. They lie in {2,4,6,8} and have total 0 mod 8 by the aligned endpoints. Generate integer offsets from the repeated word a, starting at 0. Stop just before the first prime residue set is saturated. That prefix length is exactly the maximum admissible length for that word: saturation forces a composite in every translate above that testing prime, and without saturation the desired tuple has no fixed prime divisor. Only odd primes need testing. For h≤10 the least odd prime missing the period total is at most 7, because 3·5·7>80. Thus the [collar lemma](https://github.com/eliottcassidy2000/math/blob/07e815d9a1caa1c6aa0e90b731dc4445ea098358/research/gilbreath_terminal_prime_collar_rank_skip_wheel_bound_20261214.md) limits candidate length to 6h, so primes through 59 cover the entire replay. Pieces of length h or less already meet the displayed bounds.

Independently of h, the wheel modulo 30030 breaks the permissible residues into consecutive components of size at most **42** when neighboring residues must differ by at most 8 (check cyclically). Actual primes >13 lie among these residues; a prime run with gaps at most 8 cannot cross a wheel break. Hence for every h a collar with e larger gaps has length at most 42(e+1), and for h≤10 one may replace 42 by the entry in the table. This caps the use of the displacement lemma when h is large. More generally for each fixed M a uniform bound independent of h exists: the wheel (M+1)! puts a barrier of M consecutive nonunits at offsets 2 through M+1 in every wheel period.

## Why admissibility is sufficient *conditionally*, even with the h predecessor labels

Fix an admissible extremal collar offset tuple u_0=0<u_1<...<u_(L−1) from the table. The local phase requirement also asks for h actual predecessor primes: the j-th predecessor along the ordered list must have the same mod-8 label as u_j, for 0≤j<h. Choose negative predecessor offsets in those mod-8 classes. For each odd prime q≤L+h, choose a residue missed by the collar offsets and require all predecessor offsets to avoid it as well. CRT lets each predecessor be placed in a fixed legal class in the required order. For q>L+h the extended tuple cannot fill all q classes; for q=2 all chosen offsets are even. Thus the extended tuple remains admissible.

Next impose a fixed translation progression that makes every unselected offset between the first predecessor and last collar label composite: use one distinct auxiliary prime per unselected offset, each greater than the full span, and a CRT equation forcing that auxiliary prime to divide the translated offset. No selected offset is hit by those primes. The selected affine forms on the progression remain admissible: at auxiliary primes their values are nonzero, and at any other prime the progression variable permutes the possible base residues. Dickson's conjecture then makes all selected offsets prime simultaneously for arbitrarily large translates; the other positions between them are composite. The collar is therefore genuinely consecutive, including the predecessors, and has the desired local lag-h match. This proves conditional sharpness of the table for **local collars**, not for a whole residue-matched skipped history or a Gilbreath failure. No prime-tuple hypothesis is used for the upper bounds or finite scan.

## Replay

```js
const ps=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59];
function len(a){
 let masks=ps.map(()=>0n),u=0;
 for(let i=0;i<=6*a.length;i++){
  for(let j=0;j<ps.length;j++){const p=ps[j];masks[j]|=1n<<BigInt(u%p);
   if(masks[j]===(1n<<BigInt(p))-1n)return i;
  }u+=a[i%a.length];
 }
 throw Error("period cap");
}
const cap=[2,4,6,11,11,11,10,12,14,15],cnt=[1,1,1,2,2,2,2,10,4,2];
for(let h=1;h<=10;h++){
 let a=[],best=0,n=0;
 function go(sum){if(a.length<h){for(let x=2;x<=8;x+=2){a.push(x);go(sum+x);a.pop();}return;}
  if(sum%8)return;const L=len(a);if(L>best){best=L;n=0;}if(L===best)n++;
 }go(0);if(best!==cap[h-1]||n!==cnt[h-1])throw Error("exact wheel "+h);
}
const W=30030,C=[];
for(let i=0;i<W;i++)if([2,3,5,7,11,13].every(p=>i%p))C.push(i);
const first=C.findIndex((x,i)=>x-(i?C[i-1]:C.at(-1)-W)>8);
let w=1,high=1;
for(let t=1;t<C.length;t++){
 const i=(first+t)%C.length,j=(first+t-1)%C.length;
 const d=C[i]-C[j]+(i<j?W:0);w=d<=8?w+1:1;high=Math.max(high,w);
}
if(high!==42)throw Error("wheel components");
const Z=new Uint8Array(10000001),P=[];
for(let i=2;i<Z.length;i++)if(!Z[i]){
 P.push(i);if(i*i<Z.length)for(let j=i*i;j<Z.length;j+=i)Z[j]=1;
}
const got=[];
for(let h=1;h<=10;h++){
 let k=0,best=0;for(let i=h;i<P.length;i++){
  if((P[i]-P[i-h])%8){k=0;continue;}
  k=k&&P[i]-P[i-1]<=8?k+1:1;
  if(P[i-k+1]>=101)best=Math.max(best,k);
 }got.push(best);
}
if(P.length!==664579||P.at(-1)!==9999991||got.join()!=="2,4,5,7,6,5,6,6,6,6")throw Error("actual scan");
```

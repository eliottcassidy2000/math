# Globally cheapest width-eight triple-only obstructions and the price of the first hit

The [first-prime thresholds](https://github.com/eliottcassidy2000/math/blob/8bc0c6e9ec947f63053b8b07e41cc4d158167ce3/research/gilbreath-width8-shared-prefix-triple-only-wheel-helly.md) and the [full-only comparison at prime 13](https://github.com/eliottcassidy2000/math/blob/6f5fc78e820c79fe201b8f0a9df14c4c4f86ad05/research/gilbreath-width8-full-only-wheel-helly-and-sharp-triple.md) optimize at a specified wheel. Now allow the obstructing wheel to vary. Keep the same width-eight alternating/full first two blocks with source letters 1,5, positive even C,K, a common left mark, and unit filler modulo 3. Every pair of alternative third blocks must be admissible at every wheel. At least one prime must fail for their triple union.

The minimum largest gap depends on whether the first prefix seam must have a genuine local hit:
```
                                  Either third mask       Full third masks only
Both local first hits             4,970 (p=19)           16,170 (p=17 or 19)
Only the second seam tested       2,240 (p=13)            3,780 (p=17)
```
All variants keep the strict second-to-third first hit. The relaxed rows allow the initial alternating/full word to fail the first-seam test C<3K. This distinguishes the purely modular obstruction from the one that preserves both stopping addresses.

For the strict mixed optimum, C=10, K=40, middle gap F=210, and there are exactly three third alternatives, all alternating, with letters **19,61,124**. Their marks are 770,2450,4970. At p=19 their respective omitted offsets are {7,8,10}, {4,5,7,11}, and {4,8,10,11}. Every pair has a hole; the triple has none. With full masks and both hits, there are three optimal letter triples, all listed in the replay. In particular (47,341,404) fails only the 19 wheel, not two wheels.

## Why this is a sharp global scan rather than a prime cutoff

For any feasible pair-family, the full middle block forces 210|F. The first alternating block and p=5 force 10|K (including evenness). The unit ternary condition is K≠0 mod 3, giving C≡K since 3|F. The literal first-seam test, when imposed, is C<3K, equivalently K>F/8. Positivity always gives 5K<F. A third letter must be at least floor(F/K)+6 because its mark M=F+(t−5)K is strictly greater than 2F. Its residue modulo 3 fixes the legal mask as before. These restrictions give finite F,K,t search ranges below any exhibited cap. At most 41 distinct physical offsets occur in the whole three-branch union, so no obstructing prime exceeds 41; a pair needs at most 33 offsets. The scan checks intersections for all primes through 41, never choosing different prefix frames when testing different pairs.

```js
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41], b=8;
const md=(x,p)=>(x%p+p)%p;
function possible(F,K,cap,fullOnly){
 const C=F-5*K,B=[];
 for(let p of P){
  let r=0,S=1n;for(let j=0;j<2*b;j++){r=md(r+(j<b?(j&1?C:C+K):F),p);S|=1n<<BigInt(r);}
  const all=(1n<<BigInt(p))-1n;if(S===all)return [];B.push([p,r,S,all]);
 }
 let R=[];
 for(let t=6+Math.floor(F/K);F+(t-5)*K<=cap;t++)if(t%3&&(!fullOnly||t%3===2)){
  let M=F+(t-5)*K;
  const v=B.map(([p,r,S,all])=>{for(let j=0;j<b;j++){r=md(r+(t%3===2||!(j&1)?M:C),p);S|=1n<<BigInt(r);}return all^S;});
  if(v.every(Boolean))R.push([t,M,v]);
 }
 return R;
}

function run(H,strict,fullOnly){
let best=H,log=[],tests=0;
for(let F=210;2*F<best;F+=210)for(let K=strict?10*(Math.floor(F/80)+1):10;5*K<F;K+=10){
 if(K%3===0)continue;
 const R=possible(F,K,best,fullOnly);
 for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++){
  let A=R[i][2],B=R[j][2];if(!A.every((v,k)=>v&B[k]))continue;
  for(let k=j+1;k<R.length&&R[k][1]<=best;k++){
   let C=R[k][2];if(!A.every((v,l)=>(v&C[l])&&(B[l]&C[l])))continue;
   const bad=P.filter((_,l)=>!(A[l]&B[l]&C[l]));tests++;if(!bad.length)continue;
   if(R[k][1]<best){best=R[k][1];log=[];}
   log.push([F-5*K,K,F,[R[i][0],R[j][0],R[k][0]],bad]);
  }
 }
}

return [best,log];
}
const got=[[true,false],[false,false],[false,true],[true,true]].map(([s,f])=>run(150000,s,f));
const want=[[4970,[[10,40,210,[19,61,124],[19]]]],[2240,[[580,10,630,[94,157,166],[13]]]],[3780,[[490,70,840,[20,26,47],[17]]]],[16170,[[10,40,210,[26,257,404],[17,19]],[10,40,210,[47,341,404],[19]],[10,40,210,[257,341,404],[17,19]]]]];
if(JSON.stringify(got)!==JSON.stringify(want))throw Error(JSON.stringify(got));
console.log(got);

```
These are all-wheel admissible pairs and genuine wheel obstructions for their union, not simultaneous or individual consecutive-prime realizations.

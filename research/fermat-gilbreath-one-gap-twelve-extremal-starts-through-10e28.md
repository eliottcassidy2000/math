# The 82-vertex one-defect patterns cannot start below 10^28

Start with the 14 exact [one-defect templates](https://github.com/eliottcassidy2000/math/blob/a372fcd177605d5289e52ef9b1427015e6556439/research/fermat-gilbreath-one-gap-twelve-exact-eighty-two.md) for gaps ≤10 with at most one gap 12. For every template, each prime through 43 has exactly one allowed starting class. Their CRT gives 14 distinct classes modulo 13082761331670030. The residue progressions contain **no** surviving start below 10^28 after sieving through prime 167. Thus the actual upper bound in that range is 81. Starts at most 167 have already passed a gap >12 by prime 127 or reach the gap 199–211 and then 211–223 (the two size-12 gaps cannot both be crossed); directly, checking all primes through 1009 shows no length 82 beginning at or below 167, and the gap 887–907 is too large to cross. Below 83 the main proof already excludes the exceptions.

If all 82 marked sites are prime above 83, no interior unmarked site can be prime. Indeed inserting every extra prime can only split a gap, and splitting the sole size-12 gap still spends at most one size-12 gap. A longer consecutive run would contradict the ceiling. This applies the [automatic guard argument](https://github.com/eliottcassidy2000/math/blob/ce9bb71bc66c75b5e8ab8c173350a9120d895713/research/prime-run-extremal-admissibility-automatic-interior-guards.md) to a paid gap budget. Among the extremizers the first binary half-gap depths are 10, 11, 13 with multiplicities 2, 2, 10.

Replay: use V from the linked proof. The loop joins the seven sparsest residue masks first, enumerates every surviving t in the height interval, and rejects on the remaining masks. All Number moduli and t are below 2^53; root CRT is BigInt.

```js
const check=(V,LIMIT)=>{

let best=LIMIT,seen=0,found=null;const M=13082761331670030n;const ps=[];for(let p=47;p<=167;p++)if(!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0))ps.push(p);
for(let idx=0;idx<V.length;idx++){let w=V[idx],a=0n,m0=1n;
 for(const p of [2,3,5,7,11,13,17,19,23,29,31,37,41,43]){
  const R=Array.from({length:p},(_,j)=>j).filter(j=>w.every(x=>(x+j)%p));
  if(R.length!==1)throw Error('root not unique');
  while(a%BigInt(p)!==BigInt(R[0]))a+=m0;m0*=BigInt(p);
 }
 if(m0!==M)throw Error("root modulus mismatch");
 let filters=ps.map(p=>{const a0=Number(a%BigInt(p)),m=Number(M%BigInt(p));let ok=0,mask=new Uint8Array(p);for(let t=0;t<p;t++) if(w.every(x=>(a0+m*t+x)%p)){ok++;mask[t]=1;}return {p,ok,mask};}).sort((v,u)=>v.ok/v.p-u.ok/u.p);
 let bases=[0],D=1,tmax=Number((best-a-1n)/M);
 for(let {p,mask} of filters.slice(0,7)){let b=[];for(let r of bases)for(let j=0;j<p;j++){let t=r+j*D;if(t<=tmax&&mask[t%p])b.push(t);}bases=b;D*=p;}
 for(let t0 of bases) for(let t=t0;t<=tmax;t+=D){seen++;let good=true;for(let j=7;j<filters.length;j++){let {p,mask}=filters[j];if(!mask[t%p]){good=false;break;}}if(good){best=a+M*BigInt(t);found=[idx,t,best.toString()];tmax=t-1;}}
}
return {best:best.toString(),seen,found};
};
const answer=check(V,10n**28n);
if(answer.found!==null || answer.seen!==6247759)throw Error("failed sieve");
```

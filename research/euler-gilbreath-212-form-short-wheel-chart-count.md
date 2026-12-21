# The row-paired 212-form lift has exactly 24 short wheel charts

For the [sharp 212-form compression](https://github.com/eliottcassidy2000/math/blob/a8967e8f0483cb54b5333f097b7cb0b66d1e85c6/research/gauss-gilbreath-full-cap-six-overlap-compression-212.md), fix its attaining choice: each 3623 tape starts 60 after the 5423 tape in the same column. Normalize the short row offsets to (0,a,b+60,b). A wheel chart specifies residues for a,b and the four column roots. The following counts **only the sixteen short tapes** and only avoidance of retained-site divisibility (no guard requirements).

At p=2,3,5,7,11 the local counts are 1,1,1,4,6. Thus there are exactly 24 short charts modulo 2310. All have a=0, b=990 modulo 2310. The four column phases can be chosen independently from sets of respective sizes 4,1,3,2. This is a stronger restriction than simply requiring a nonempty safe phase at each prime.

At 7 the unique row pair is (a,b)=(0,3), and the four column sets are {2,5},{5},{5},{2,5}. At 11 the unique pair is (0,0), and the sets are {2,7},{7},{2,7,8},{7}. At 2,3,5 the unique row pair is (0,0) and all columns are 1. CRT yields the stated counts and the congruence b=990.

For comparison, the same local chart counts at primes 13,17,19,23 are 261,1255,6862,165116; the number of feasible pairs (a,b) is respectively 44,114,240,485. The freedom at these primes is not itself a guard-placement certificate.

## Exact replay

```js
const P=['3263','3245','3623','5423'], S=['453436','615436','633436','435436'];
function off(w){let s=0;return [0,...Array.from(w,x=>s+=2*Number(x))];}
const T=P.map(a=>S.map(b=>off(a+b)));
function charts(p){
 let F=0,pairs=[];
 for(let a=0;a<p;a++)for(let b=0;b<p;b++){
  const R=[0,a,(b+60)%p,b];
  const C=S.map((_,j)=>Array.from({length:p},(_,r)=>r)
   .filter(r=>R.every((v,i)=>T[i][j].every(t=>(r+v+t)%p))));
  const count=C.reduce((s,U)=>s*U.length,1);
  if(count){F+=count;pairs.push([a,b,C]);}
 }
 return {F,pairs};
}
const q=[2,3,5,7,11,13,17,19,23].map(charts);
if(q.map(x=>x.F).join()!=='1,1,1,4,6,261,1255,6862,165116')throw Error('charts');
if(q.map(x=>x.pairs.length).join()!=='1,1,1,1,1,44,114,240,485')throw Error('pairs');
if(q.slice(0,5).some(({pairs},i)=>pairs[0][0]!==0||
   pairs[0][1]!==990%[2,3,5,7,11][i]))throw Error('row');
```

This counts residue choices before guard placement and before simultaneous primality. It does not classify other possible attaining overlap layouts.

# The tenfold two-field witness has normalized span 14,297

The [arbitrary zero-mask fringe census](https://github.com/eliottcassidy2000/math/blob/bd113c2b0412aa74da6132e95cace4a529a6083c/research/gilbreath-six-head-all-zero-deficit-masks.md) obtains least multiplier 10 at L=106, with unforced fields 103 and 101. Under the same two-field profile (one zero at 103, none at 101), restrict the actual deficits to positive decreasing integer multiples of the forced odd primorial P, and minimize the plateau height after normalizing the smallest head entry to zero. The exact minimum is **14,297 P**. The normalized deficits are
```
14297, 10803, 9779, 9682, 5042, 2
```
and the corresponding normalized head is 0,3494,4518,4615,9255,14295 with plateau 14297. Prime 103 vetoes 2–5, and prime 101 vetoes 1 and 6–9. The forbidden multipliers are shifts divided by P; normalizing the deficits by P accounts for the same scaling in the congruences.

To exhaust all competitors, the single zero at 103 permits at most four vetoes; the no-zero field at 101 permits at most five. Thus they partition the first nine multipliers into a four-set and five-set. For each proposed partition and zero address, recursively assign a head slot to an unmet (multiplier,hole) pair, retaining its required residue. Leave all unused slots free but nonzero in that field. This records all relevant partial CRT charts. For each paired chart, greedily choose the smallest positive allowed residue at the last slot and thereafter, moving backward, the smallest allowed integer strictly above its successor. This minimizes each deficit coordinate by induction because any preceding threshold only gets weaker when its successor shrinks. The 600 compatible charts give the stated global minimum in this profile and normalization. Only zero address 3 can attain the nine vetoes here. No claim is made for other fringe primes, other profiles or deficits not chosen as multiples of P.

This is the same constructive idea as preserving a marked overlap rather than precommitting a completion: the last deficit's 101-residue is free in the winning chart, and using that freedom reduces the span. It does not certify any new packet of consecutive primes.

```js
const P=103,Q=101,mod=(x,p)=>(x%p+p)%p;
const en=function en(p,Z,H,K){let R=new Map(),A=Array(6).fill(null);for(let i of Z)A[i]=0;const J=K.flatMap(k=>H.map(h=>[k,h]));function go(){let pick=null;for(let[k,h]of J){if(A.some((a,i)=>a===mod(k*(i-h),p)))continue;let O=[];for(let i=0;i<6;i++)if(i!==h&&A[i]===null)O.push([i,mod(k*(i-h),p)]);if(!O.length)return;if(!pick||O.length<pick.length)pick=O;}if(!pick){R.set(A.join(','),A.slice());return;}for(let[i,a]of pick){A[i]=a;go();A[i]=null;}}go();return [...R.values()];};
let seen=0, best=Infinity, witness;
for(let h=0;h<6;h++)for(let K=1;K<512;K++)if(K.toString(2).replaceAll("0","").length===4){
 const ks=Array.from({length:9},(_,i)=>i+1).filter(k=>K>>(k-1)&1),
 ls=Array.from({length:9},(_,i)=>i+1).filter(k=>!(K>>(k-1)&1));
 for(let U of en(P,[h],[3,4,5].filter(j=>j!==h),ks))
 for(let V of en(Q,[],[5],ls)){
  if(h!==3)throw Error("unexpected zero address");
  seen++;const D=[];
  for(let i=5;i>=0;i--){
   let x=i===5?1:D[i+1]+1;
   while((U[i]===null?x%P===0:x%P!==U[i])||(V[i]===null?x%Q===0:x%Q!==V[i]))x++;
   D[i]=x;
  }
  if(D[0]<best){best=D[0];witness=D;}
 }
}
if(seen!==600||best!==14297||witness.join()!=="14297,10803,9779,9682,5042,2")throw Error("span");
const hit=(p,k,j)=>Array.from({length:6-j},(_,i)=>i+j).every(h=>witness.some((x,i)=>(x-k*(i-h))%p===0));
for(let k=1;k<=10;k++)if((hit(P,k,3)||hit(Q,k,5))!==(k<10))throw Error("veto");
```

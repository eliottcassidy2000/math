# Exact cap-twelve wheel fence: 164 gaps and 32 extremal words

Apply [the cap-ten wheel-chain compiler](https://github.com/eliottcassidy2000/math/blob/070b74a9b88a2d5bc195c3593514204e924add2a/research/shannon-gilbreath-exact-cap-ten-run-74-and-spike-density.md) at half-gap cap 6, i.e. ordinary gap cap 12. The exact all-wheel admissible ceiling is **164 raw gaps**; there are exactly **32** extremal words, each of ordinary span 1066. Of these, four become wholly binary at depth 12 and 28 at depth 13. The latter assertion is only about the 32 extremizers, not every cap-twelve word.

The initial 19-wheel allows 213 gaps. Testing length 165 leaves successively 18,10,4,2,4,4,4,4,4,4,0 chains (ending at wheel 59). At length 164 the bank first reaches its final count of 32 at wheel 53 and stays 32 up to 163. A word of 164 gaps has 165 marks, so larger primes cannot cover them. The exact search retains maximal chains, then removes one class at each new prime and splits at barriers larger than 6. At the final ceiling a surviving word has to equal its full chain, so the count is not of overlong charts or merely local masks.

An actual consecutive odd-prime run of 165 such gaps beyond 166 would be all-wheel admissible (no prime in the needed wheels can itself be in the run). Early starts at odd primes ≤166 have maximum capped run 31, from 127 to 293. Thus every actual n-gap window requires at least max(0,ceil((n−164)/165)) gaps above 12. In the relaxed admissibility model the bound is attained: repeat a 164-gap word at an interblock shift divisible by all odd primes through the total number of marks, choosing the shift large enough to make only the joins exceed cap. This argument does not assert primality of the marked tuple, let alone a binary leading wall.

The ordinary cap jump 10→12 changes the all-wheel capacity from 74 to 164; retaining just the first wheel would have estimated 213. That is why a larger background cap cannot be extrapolated from the first threshold or a unilateral large spike.

```js
const P=[3,5,7,11,13,17,19],W=P.reduce((a,b)=>a*b,1),A=new Uint8Array(W);
for(let p of P)for(let j=0;j<W;j+=p)A[j]=1;
let R=[];for(let i=0;i<W;i++)if(!A[i])R.push(i);
let br=[];for(let k=0;k<R.length;k++)if((k===R.length-1?W+R[0]:R[k+1])-R[k]>6)br.push(k);
function scan(L){
 let bank=new Map;
 for(let k=0;k<br.length;k++){let i=(br[k]+1)%R.length,j=br[(k+1)%br.length],n=(j-i+R.length)%R.length+1;if(n<=L)continue;
  let S=Array.from({length:n},(_,l)=>{let z=R[(i+l)%R.length];return z<R[i]?z+W-R[i]:z-R[i]});bank.set(S.join(),S);
 }
 let counts=[bank.size];
 for(let p of plist.filter(p=>p>19&&p<=214)){
  if(!bank.size)break;let next=new Map;
  for(let S of bank.values())for(let r=0;r<p;r++){
   let T=[];function flush(){if(T.length>=L+1){let V=T.map(z=>z-T[0]);next.set(V.join(),V)}T=[]}
   for(let x of S){if(x%p===r)continue;if(T.length&&x-T.at(-1)>6)flush();T.push(x)}flush();
  }
  bank=next;counts.push(bank.size);
 }
 return {counts,bank};
}

const plist=[];for(let p=2;p<=214;p++)if(plist.every(q=>p%q))plist.push(p);
const a=scan(164),b=scan(165);
if(b.counts.join()!=="18,10,4,2,4,4,4,4,4,4,0"||a.bank.size!==32)throw Error("extent");
let depths=[];
for(const S of a.bank.values()){
 if(S.length!==165||S.at(-1)!==533)throw Error("span");
 let g=S.slice(1).map((x,i)=>x-S[i]),t=0;
 while(Math.max(...g)>1){g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));t++}
 depths.push(t);
}
if(depths.filter(t=>t===12).length!==4||depths.filter(t=>t===13).length!==28)throw Error("fold");
const p=[];for(let n=2;n<3000;n++)if(p.every(q=>n%q))p.push(n);
let best=0,h;
for(let i=1;p[i]<=166;i++){let j=i;while(p[j+1]-p[j]<=12)j++;if(j-i>best){best=j-i;h=[p[i],p[j]]}}
if(best!==31||h.join()!=="127,293")throw Error("early");
```

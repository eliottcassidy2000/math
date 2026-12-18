# At 18 returns the two edges lose complementary old guards

For the cap-291 hub, take any physical 18-return tape passing every individually 18-permissive prime. [Neményi's loss-transversal result](https://github.com/eliottcassidy2000/math/blob/946af243699e7a71906a5e8a76455c873535ff16/research/gilbreath-hub-window-loss-transversals-and-eighteen-return.md) forces the 17-return suffix to fail its 677 test. The prefix has a different forced loss: **it always fails both 541 and 593**, even when it already fails 677. Across both windows the exact joint pass/fail support is a **free three-bit cube**:
 
| 17-return window | 541 | 593 | 677 |
|---|---|---|---|
| First (prefix) | forced fail | forced fail | free |
| Last (suffix) | free | free | forced fail |

Every assignment to the three free entries has a distinct witnessed 18-return tape, directly checked by taking raw endpoint residues at all 355 relevant guards. These are not independent under a probability distribution; the assertion is that all eight patterns are possible.

## The two new single-block vetoes

For a prefix to pass 541 it needs its only 17-return phase, 201; 467 on the whole tape has sole phase 361. They disagree only at full return 2, block 5: 541 allows {1,2} and 467 allows {0}. For 593 the phase is 282; whole-tape 463 has sole phase 233. The only conflict is at full return 14, block 2: 593 allows {0} and 463 allows {1,2}.

Across all 355 whole-tape primes, 467 and 463 are the **unique single-guard explanations** of those respective prefix losses. The only single-guard suffix vetoes at 677 are exactly the three already exhibited (463,467,691). No pair of whole-tape guards produces any additional veto on these six named tests without already including one of their individual vetoes. The same census checks old guards 463 and 467, necessarily persistent from 18 to its windows.

This sharpens the hitting-set reasoning: knowing that each window loses a transversal of the old inconsistent banks does not tell you which losses are unavoidable at each boundary. The named options within a single block do. The six flags project to the three free ones above; none should be silently identified with the measured height of a prime gap.

## Replay

Use `O` from the [five-block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), as in the [depth-seven census](https://github.com/eliottcassidy2000/math/blob/263aa442af619ff244d3b7e8c4ca2bb1a3a6f49a/research/gilbreath-hub-seven-unique-triple-two-block-certificate.md). A prime's word box records which whole-word IDs are allowed at every return; neighboring returns use the same phase shifted by 60060.
```js

function bank(O,m){
const P=[];for(let p=2;p<=180*m+1;p++)if(P.every(q=>p%q))P.push(p);
return P.filter(p=>p>=17).flatMap(p=>{const R=Array(p).fill(0n);O.forEach((w,i)=>{const bad=new Set(w.map(o=>(p-o%p)%p));for(let r=0;r<p;r++)if(!bad.has(r))R[r]|=1n<<BigInt(i)});
 const H=R.map((_,r)=>[r,Array.from({length:m},(_,j)=>R[(r+60060*j)%p])]).filter(([,h])=>h.every(Boolean));return H.length?[{p,H}]:[];});}

function census(O){
const F=(1n<<108n)-1n,C=bank(O,17),D=bank(O,18),old=[463,467,541,593,677],tests=[];
const meet=(a,b)=>{const s=[];for(let i=0;i<18;i++){const x=a[i]&b[i];if(!x)return null;s.push(x);}return s;};
for(const p of old)for(let o=0;o<=1;o++){
 const actual=C.find(z=>z.p===p).H, H=actual.map(([r,w])=>o?[F,...w]:[...w,F]);
 const one=[],two=[],cache=[];
 for(const x of D){const V=H.flatMap(h=>x.H.map(([,w])=>meet(h,w)).filter(Boolean));if(!V.length)one.push(x.p);else cache.push([x,V]);}
 for(let i=0;i<cache.length;i++){
  const [a,V]=cache[i];for(let j=i+1;j<cache.length;j++){const b=cache[j][0];if(!V.some(v=>b.H.some(([,w])=>v.every((e,k)=>e&w[k]))))two.push([a.p,b.p]);}
 }
 tests.push({p,o,one,two,ph:actual.map(([r])=>r)});
}
return {count:D.length,tests};

}
const z=census(O);
if(z.count!==355||JSON.stringify(z.tests.map(({p,o,one,two,ph})=>[p,o,one,two,ph]))!=="[[463,0,[],[],[103,233]],[463,1,[],[],[103,233]],[467,0,[],[],[178,361]],[467,1,[],[],[178,361]],[541,0,[467],[],[201]],[541,1,[],[],[201]],[593,0,[463],[],[282]],[593,1,[],[],[282]],[677,0,[],[],[117]],[677,1,[463,467,691],[],[117]]]")throw Error("single/pair census");

const rows=[[0,[2,96,24,12,6,72,47,15,74,7,48,73,6,14,0,72,0,0]],[1,[2,96,24,12,24,72,47,0,14,7,12,75,78,14,36,6,72,0]],[2,[26,72,97,12,18,74,45,3,86,6,85,72,6,14,0,0,72,2]],[3,[2,96,61,12,24,72,47,36,23,79,12,72,102,14,0,6,72,0]],[4,[2,96,1,12,24,78,41,0,14,7,48,76,78,12,36,0,72,72]],[5,[2,96,25,12,96,78,41,0,14,7,12,75,78,12,36,6,72,72]],[6,[26,72,37,12,96,80,39,0,20,42,85,81,102,12,36,0,72,72]],[7,[2,96,37,12,24,78,41,36,23,79,12,72,102,12,0,6,72,0]]];
function pass(w,p){
 const b=new Set();for(let j=0;j<w.length;j++)for(const o of O[w[j]])b.add((60060*j+o)%p);
 return b.size<p;
}
const current=bank(O,18).map(x=>x.p);
for(const [mask,w] of rows){
 if(!current.every(p=>pass(w,p)))throw Error("whole tape");
 const L=w.slice(0,17),R=w.slice(1);
 if(pass(L,541)||pass(L,593)||pass(R,677))throw Error("forced tests");
 const v=Number(pass(L,677))+2*Number(pass(R,541))+4*Number(pass(R,593));
 if(v!==mask)throw Error("wrong signature");
}
```
Primes above 3241 cannot exclude a particular 18-return tape because there are only 3241 physical endpoints. This is a wheel theorem, not actual prime realization.

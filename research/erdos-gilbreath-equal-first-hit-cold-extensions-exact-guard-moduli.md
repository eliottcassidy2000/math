# Identical first-hit labels, three different composite-guard prices

**FINITE-EXACT.** Start with the [equal-height shift-three word](https://github.com/eliottcassidy2000/math/blob/7d5020d875449b9d877f722c05e2b7140a276a1d/research/erdos-gilbreath-shift-three-forced-stencil-bounded-first-hit-maxima.md) `231543327` of ordinary half-gaps. The depth-five hits at columns 0 and 3 both have height 2. Record the first **positive** depth where a column exceeds 1, or a dash if it does not. Appending any of 2, 3, 5 gives the same entire label vector `[5,1,1,5,4,3,2,1,1,-]`. Each extension leaves the nine existing labels unchanged and adds one column with no positive-depth hit. Nevertheless the smallest squarefree composite-guard modulus (including the parity factor) is:

| appended half-gap | new endpoint offset | new even interlopers | minimum modulus | one start residue |
| --- | ---: | --- | ---: | ---: |
| 2 | 64 | 62 | 9,699,690 | 6,848,857 |
| 3 | 66 | 62,64 | 223,092,870 | 123,245,137 |
| 5 | 70 | 62,64,66,68 | 588,153,930 | 46,800,727 |

The first extension reuses exactly the [old optimal wheel](https://github.com/eliottcassidy2000/math/blob/d8296a126e576927ec66f4b621a922993ee985fb/research/riemann-gilbreath-shift-three-equal-depth-five-first-start-and-guard.md). The second costs exactly 23 times the old modulus. The third optimum is the old modulus times 23·29/11: the optimum need not preserve the prime factors of its prefix. In particular an algorithm that freezes earlier guard choices can miss the optimum even when it knows the entire first-hit diagram. The extension by 5 is realized by actual consecutive primes at the original start 39,467,229,817; the other two are admissible templates here. The free optimal congruence for the 5 extension is not the congruence of that actual start.

This complements [a cold extension with no new interlopers](https://github.com/eliottcassidy2000/math/blob/a7087032696fa0f7f434f362f5a6a949279906a0/research/weil-gilbreath-cold-extension-free-guard-exchange-anchored-stability.md): an endpoint can rule out an old residue even if no new composite needs forcing. In the present board, both effects are exposed by keeping the endpoint row and coverage masks separate from the triangular first-hit row. This is the same distinction as the old [staircase address versus survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) card: a correct geometric label does not retain its arithmetic certificate. It does not bound the anchored prime-2 boundary.

## Exactness and replay

For span S, keep the even interlopers J and allow each odd prime p one residue r avoiding all endpoints. A choice covers exactly the interlopers congruent to −r mod p. For every prime above S each such choice covers at most one site and is automatically endpoint-safe. Therefore any solution can replace its primes >S by the smallest equally many primes >S, with no product increase. At most |J| of these are needed; the primes through 250 include at least |J| primes >S in all three rows. This makes the search complete. Branch at an uncovered site over its possible unused prime/residue options; pruning when the product already meets the incumbent is valid. The product identifies used primes, and covered mask plus those primes is the whole future state. Every displayed modulus is below 2^53; the supplied initial upper bounds and all products actually compared (at most 250 times those bounds) are also below 2^53. Endpoint tuples are globally admissible: the displayed CRT residues give safety for selected primes, and all omitted primes at most the number of forms can be checked directly.

Copy into Node.js. The search is initialized one above an independently checked feasible modulus.
```js
function opt(E,B){
const S=E.at(-1),J=Array.from({length:S/2},(_,i)=>2*i).filter(o=>!E.includes(o)),P=[];
for(let p=2;p<=250;p++)if(P.every(q=>p%q))P.push(p);
const V=J.map(()=>[]),F=(1<<J.length)-1;
for(const p of P.slice(1))for(const o of J){const r=(p-o%p)%p;if(E.some(x=>(x+r)%p===0))continue;
let m=0;for(let k=0;k<J.length;k++)if((J[k]+r)%p===0)m|=1<<k;
const i=J.indexOf(o);V[i].push([p,r,m]);}
let ans, nodes=0;const seen=new Map();
function f(q,m,L){if(m===F){B=q;ans=L;return;}
if(seen.get(q)?.has(m))return;if(!seen.has(q))seen.set(q,new Set());seen.get(q).add(m);nodes++;
let W;for(let i=0;i<J.length;i++)if(!(m>>i&1)){
 const U=[];for(const z of V[i]){if(z[0]*q>=B)break;if(q%z[0])U.push(z);}if(!U.length)return;if(!W||U.length<W.length)W=U;}
 for(const z of W)if(z[0]*q<B)f(q*z[0],m|z[2],L.concat([z]));}
f(2,0,[]);let r=1,q=2;if(ans)for(const [p,s] of ans){while(r%p!==s)r+=q;q*=p;}
return {B,r,ans:ans?.map(x=>x.slice(0,2)),nodes};
}
const O=[0,4,10,12,22,30,36,42,46,60];
function prime(n){if(n%2===0)return n===2;for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;return n>1;}
for(const [h,B,r] of [[2,9699690,6848857],[3,223092870,123245137],[5,588153930,46800727]]){
 const E=[...O,60+2*h], J=Array.from({length:h+30},(_,i)=>2*i).filter(i=>!E.includes(i)),P=[];
 for(let p=2;p<=250;p++)if(B%p===0 && prime(p))P.push(p);
 if(P.reduce((a,b)=>a*b,1)!==B||E.some(i=>P.some(p=>(r+i)%p===0))||J.some(i=>!P.some(p=>(r+i)%p===0)))throw Error("guard");
 for(const p of [2,3,5,7,11])if(new Set(E.map(e=>e%p)).size===p)throw Error("wheel");
 const got=opt(E,B+1);if(got.B!==B||!got.ans)throw Error("optimum");
 let a=[2,3,1,5,4,3,3,2,7,h],H=Array.from(a,()=>"-");
 for(let t=1;a.length>1;t++){const b=a.slice(1).map((x,i)=>Math.abs(x-a[i]));a=b;
  for(let i=0;i<a.length;i++)if(H[i]==="-"&&a[i]>1)H[i]=t;
 }
 if(H.join()!=="5,1,1,5,4,3,2,1,1,-")throw Error("first hit");
 if(h===5){const x=39467229817;for(let i=0;i<=70;i++)if(prime(x+i)!==E.includes(i))throw Error("consecutive");}
 console.log(h,got);
}
```

# A cold column changes the cheapest free guard but not the anchored guard

Take a shift of two inputs and count row zero. Start with the union of half-gap windows
`1,5,1,5,4,3,2` and append the cold half-gap **1**. The left and shifted windows grow from width five to six. Their first hot marks are both (depth 1, height 4) throughout, and both apex heights stay **3**, moving from depth 4 to 5. The extension is observed on consecutive primes:
```
6264329, 6264331, 6264341, 6264343, 6264353,
6264361, 6264367, 6264371, 6264373.
```
Delete the final prime for the shorter block. This witness is from the [shift-two first-hot census](https://github.com/eliottcassidy2000/math/blob/e36c7ec9b94648a8f521e4e3af1c5f59ace5acdb/research/weil-gilbreath-translated-first-hot-cell-and-comparison-blindness.md); the new comparison is the exact before/after price and its dependence on the address.

| Window width | Minimum free even guard modulus | Attaining residue | Minimum modulus through the observed start |
|---:|---:|---:|---:|
| 5 | 30030 | 29219 | 22059030 |
| 6 | 39270 | 6119 | 22059030 |

The actual new gap is 2, so there is **no new odd interloper** to guard. The prime requirement at offset 44 kills the old free wheel: 29219+44 is divisible by 13, and 29219 is the unique valid residue modulo 30030 on the short word. No other wheel built solely from primes up to 13 can serve the longer word: it could otherwise be extended to modulus 30030 by choosing allowed residues independently at the unused primes. For both displayed free optima, the same residues at 2,3,5,7,11 guard everything except offset 18. On the short word use 13, and on the long word use 17. The two optimal moduli are not related by divisibility. In particular a larger free optimum is not necessarily a refinement of an old minimizing progression.

This contrasts with a general **anchored stability** fact. Fix an observed consecutive-prime block and append its next prime at distance 2. Every old marked odd interloper is smaller than that new prime, so no prime factor available to guard it can coincide with the new prime. There are no additional odd interlopers. The eligible guard sets, and therefore the entire minimum anchored index problem, are unchanged. In the example the minimum uses the primes 2,3,5,7,17,37,167 in both cases. It does not pass through the free optimum's residue.

For comparison, `1,5,1,5` extended by 1 preserves the free wheel `197 mod 210`. Its first-hit marks remain (1,4), but its apices cool from (4,4) to (0,0). Retaining a first-hit mark does not imply retaining a terminal hot apex.

## Exact check

The [all-prime guard dynamic program](https://github.com/eliottcassidy2000/math/blob/50500d848d3aaf7a66fe77fa278d30aa5f09d78e/research/weil-gilbreath-first-hot-width-fourteen-cheapest-common-wheel.md) enumerates allowed residues and guard coverage masks, and minimizes the product. Once a prime p is bigger than half the span it can only cover one even offset, and any missing offset can be assigned such a prime. This gives a finite exact cover test, not a prime probability comparison. Below the observed anchored prime all eligible factors arise from actual interloper factorizations. Exact trial division checks the nine displayed primes and verifies there is no skipped prime.

Archive lenses: [physical address versus clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) separates the observed start from a freely chosen residue; [shared witness gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) makes both windows keep the same class; [local update versus global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) separates the boundary first hit from the moving apex. This is a local guard result, not a uniform prime-gap bound.

```js
const isP=n=>{for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>1;};
const primes=Array.from({length:600},(_,i)=>i+2).filter(isP);
function free(G, constraints={},bound=10n**100n){
 const O=[0];for(const g of G)O.push(O.at(-1)+2*g);
 const J=[];for(let j=2;j<O.at(-1);j+=2)if(!O.includes(j))J.push(j);
 const small=primes.filter(p=>p>2&&2*p<=O.at(-1)), single=primes.filter(p=>2*p>O.at(-1)&&p>2);
 const full=(1n<<BigInt(J.length))-1n;
 let dp=new Map([[0n,[2n,[[2,1]]]]]);
 for(const p of small){
  const forced=Object.hasOwn(constraints,p);
  const opts=new Map();
  for(let r=0;r<p;r++)if((!forced||r===constraints[p])&&O.every(j=>(r+j)%p)){
   let k=0n;J.forEach((j,i)=>{if((r+j)%p===0)k|=1n<<BigInt(i);});
   if(k||forced)opts.set(k,r);
  }
  const next=forced?new Map():new Map(dp);
  for(const [m,[v,L]] of dp)for(const [k,r] of opts){
   const m1=m|k,v1=v*BigInt(p);
   if(v1<=bound&&(!next.has(m1)||v1<next.get(m1)[0]))next.set(m1,[v1,[...L,[p,r]]]);
  }
  dp=next;
 }
 let best=null;
 for(const [m,[v,L]] of dp){
  let z=v,i=0;const add=[];
  for(let j=0;j<J.length;j++)if(!(m>>BigInt(j)&1n)){const p=single[i++];z*=BigInt(p);if(z>bound||(best&&z>best[0]))break;add.push([p,(p-J[j]%p)%p]);}
  if(z<=bound&&(!best||z<best[0]))best=[z,[...L,...add]];
 }
 if(!best)return null; const [M,L]=best;let r=0n,m=1n;for(const [p,a] of L){while(r%BigInt(p)!==BigInt(a))r+=m;m*=BigInt(p);}
 if(m!==M||O.some(o=>L.some(([p])=>(r+BigInt(o))%BigInt(p)===0n))||J.some(o=>!L.some(([p])=>(r+BigInt(o))%BigInt(p)===0n)))throw Error("bad CRT");
 return {M:String(M),r:String(r),L,span:O.at(-1),sites:O.length,omissions:J.length,states:dp.size};
}
function factors(n){const out=[];for(let p=2;p*p<=n;p++)if(!(n%p)){out.push(p);do n/=p;while(!(n%p));}if(n>1)out.push(n);return out;}
function anchored(G,z){
 const O=[0];for(const g of G)O.push(O.at(-1)+2*g);
 const J=[];for(let t=2;t<O.at(-1);t+=2)if(!O.includes(t))J.push(t);
 const opts=J.map(j=>factors(z+j)).sort((a,b)=>a.length-b.length);let best;
 function f(L,v){if(best&&v>=best[0])return;const sel=opts.find(o=>o.every(p=>!L.includes(p)));if(!sel){best=[v,L];return;}for(const p of sel)f([...L,p],v*BigInt(p));}
 f([2],2n);return best?[String(best[0]),best[1]]:null;
}


const a=[1,5,1,5,4,3,2], b=[...a,1], start=6264329;
const A=free(a,{},30030n),B=free(b,{},39270n);
if(A.M!=="30030"||A.r!=="29219"||B.M!=="39270"||B.r!=="6119")throw Error("free");
for(const w of [a,b])if(anchored(w,start)[0]!=="22059030")throw Error("anchored");
const old=free([1,5,1,5],{},210n),same=free([1,5,1,5,1],{},210n);
if(old.M!==same.M||old.r!==same.r)throw Error("unchanged wheel");
const offsets=w=>w.reduce((L,x)=>(L.push(L.at(-1)+2*x),L),[0]);
const O=offsets(b), hits=[];
for(let j=0;j<=44;j++)if(isP(start+j))hits.push(j);
if(String(hits)!==String(O))throw Error("not consecutive");
function wall(w){const h=[];while(w.length){h.push(w[0]);w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return [h.findIndex(x=>x>1),h[1],h.at(-1)];}
for(const w of [a,b])for(const v of [w.slice(0,-2),w.slice(2)])if(String(wall(v))!=="1,4,3")throw Error("mark");
const targ=[2,3,5,7,11,13],o=offsets(a), j=Array.from({length:21},(_,i)=>2*i).filter(i=>!o.includes(i)),res=[];
for(let z=1;z<30030;z+=2)if(o.every(i=>targ.every(p=>(z+i)%p))&&j.every(i=>targ.some(p=>(z+i)%p===0)))res.push(z);
if(String(res)!=="29219"||(29219+44)%13)throw Error("old wheel");
```

# Four primes are necessary and sufficient for a one-erasure cap-42 fingerprint

The [extension census](https://github.com/eliottcassidy2000/math/blob/d82083c1af5d8f574937597ab293c5ea0c833ac8/research/gilbreath-cap42-one-shift-erasure-extend-fingerprint.md) keeps the clean three-prime bank and adds two names. Removing that constraint saves one prime name, but costs two named offsets at the smallest ceiling. On the same 113 moment aliases:

* No three prime names suffice **even without a ceiling**, using all 16 shifts.
* The smallest feasible prime ceiling is 29 even with an unlimited number of names below the ceiling. Exactly two four-prime banks work at 29.
* {13,17,23,29} needs 12 shifts (8 optimal choices). {17,19,23,29} needs 11 shifts (one choice): {0,2,42,54,80,150,152,200,222,270,294}.

This optimizes names and then shifts at the least ceiling. The previously known five-name, nine-shift bank remains better if named offsets are the scarce resource. The result concerns recovering these aliases, not primality.

## Proof and exact replay

Make one coverage obligation for each pair and each possibly erased shift. A prime covers that obligation if it separates the pair at any *other* shift. The full bank covers every obligation exactly when it survives ambiguous erasure of any one shift. Factor all 16 entries of each candidate; a proper divisor flag cannot come from outside this finite inventory. There are 3,689 primes distinguishing at least one pair. For the uncapped lower bound, recursively branch only on primes covering a fixed currently uncovered obligation, ordered by number of eligible primes. Any successful bank contains a prime on that list, so all banks of size at most three are excluded without an arbitrary prime cutoff. The smallest first branch has 44 options.

Take H and full from the [original 576-word replay](https://github.com/eliottcassidy2000/math/blob/b1874f75f2f459c6e23a481f475b0fdfa5c12b49/research/riemann-gilbreath-six-chunk-full-profile-prime-veto.md) by pushing each n alongside total++. Append this code:
```js
const G=new Map();for(const n of full){const v=Array(8).fill(0);for(let i=0;i<18;i++){const x=Math.floor(n/4**i)%4;v[x]++;v[4+x]+=i}const k=n%64+"|"+v.join();if(!G.has(k))G.set(k,[]);G.get(k).push(n)}
const pairs=[];for(const a of G.values())for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)pairs.push([a[i],a[j]]);
if(pairs.length!==113)throw Error(pairs.length);

const sieve=new Uint8Array(262145), primes=[];for(let p=2;p<sieve.length;p++)if(!sieve[p]){primes.push(p);for(let j=p*p;j<sieve.length;j+=p)sieve[j]=1;}
const fac=new Map();for(const n of new Set(pairs.flat())){const B=new Map();for(const [j,h] of H.entries()){let m=n+h;for(const p of primes){if(p*p>m)break;if(m%p===0){B.set(p,(B.get(p)||0)|1<<j);do{m/=p;}while(m%p===0);}}if(m>1&&m<n+h)B.set(m,(B.get(m)||0)|1<<j);}fac.set(n,B);}
const C=new Map(), W=[];for(const [i,[x,y]] of pairs.entries()){const A=fac.get(x),B=fac.get(y);const M=new Map();for(const p of new Set([...A.keys(),...B.keys()])){const s=(A.get(p)||0)^(B.get(p)||0);if(!s)continue;M.set(p,s);let v=C.get(p)||0n; for(let j=0;j<16;j++)if(s&~(1<<j))v|=1n<<BigInt(16*i+j);C.set(p,v);}
for(let j=0;j<16;j++)W.push([1n<<BigInt(16*i+j),[...M.keys()].filter(p=>M.get(p)&~(1<<j))]);}
W.sort((a,b)=>a[1].length-b[1].length);const ALL=(1n<<1808n)-1n;const ans=new Set();
function f(L,v){if(v===ALL){ans.add(L.sort((a,b)=>a-b).join());return}if(L.length===3)return;const [_,c]=W.find(([bit])=>!(v&bit));for(const p of c)f(L.concat(p),v|C.get(p));}
f([],0n);
if(C.size!==3689||ans.size!==0||W[0][1].length!==44)throw Error("uncapped lower bound");
const ps=[5,11,13,17,19,23,29], small=[];
for(let z=1;z<128;z++){
 const B=ps.filter((_,i)=>z>>i&1);
 if(B.length!==4||B.reduce((s,p)=>s|C.get(p),0n)!==ALL)continue;
 const D=H.map((_,j)=>pairs.reduce((u,[x,y],i)=>B.some(p=>(((fac.get(x).get(p)||0)^(fac.get(y).get(p)||0))>>j)&1)?u|(1n<<BigInt(i)):u,0n));
 let n=17,N=0;
 for(let s=1;s<65536;s++){let k=0,t=s,a=0n,b=0n;for(;t;t&=t-1){k++;const r=D[31-Math.clz32(t&-t)];b|=a&r;a|=r;}
  if(k>n||b!==(1n<<113n)-1n)continue;if(k<n){n=k;N=0;}N++;
 }
 small.push([B,n,N]);
}
if(String(small)!==String([[[13,17,23,29],12,8],[[17,19,23,29],11,1]]))throw Error("capped census");
const below=ps.slice(0,-1).reduce((s,p)=>s|C.get(p),0n);
if(below===ALL)throw Error("ceiling");
```

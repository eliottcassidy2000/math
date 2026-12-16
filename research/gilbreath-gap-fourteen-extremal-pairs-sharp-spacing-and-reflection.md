# Sharp spacing between two cap-14 extremal runs

The [253-prime ceiling and 66 cap-14 templates](https://github.com/eliottcassidy2000/math/blob/07e060470dcbb351308db82dcadd9b66d56e64ba/research/prime-run-gap-fourteen-admissible-ceiling-253.md) and [unique 89# starting addresses](https://github.com/eliottcassidy2000/math/blob/a98e294f84e83f60e772864cf0c2e92e0bb7e9fc/research/prime-run-cap-fourteen-starts-through-10e56.md) imply an exact pair problem. Any two actual 253-prime runs with ordinary gaps at most 14 have their starts at distance at least

  **1089641354074891458532678102420100564818040** (about 1.090·10^42).

The least distance from the last prime of the first run to the first prime of the second is

  **1089641354074891458532678102420100564816250**.

Both are sharp for simultaneous wheel admissibility. Attainment by actual primes remains conditional on Dickson for the union of the two named templates. The finite exclusion on starting height from the earlier note is separate from this bound on the **distance between** starts.

## Exact result and residue reduction

The unique start-minimizing ordered pair uses a 1790-diameter template followed by an 1800-diameter template (zero-based indices 6,44 in lexicographic order below). The reflected ordered pair (8,24) has start distance ten larger, but the same last-to-first gap. They are the only possibilities at or below the stated minimum start distance plus ten. Since no first template has diameter >1800, this also proves sharpness of the last-to-first gap. If the two templates must be identical, the same sieve excludes start spacings through (2·10^9) times 89# (about 4.754·10^43); no exact same-template optimum is claimed.

For template V_i let S_i(p) be the starts that keep all 253 named sites nonzero mod p, and a_i its unique phase mod M=89#. A rightward displacement D must have D≡a_j−a_i mod M. At p>89 it must also lie in the **difference set** S_j(p)−S_i(p), since the two runs need one common first start. These are sufficient for union admissibility: independently choose one witness per prime and glue the starts by CRT. No prime above 506 can be filled by the union. All primes used to disqualify an actual pair are smaller than the earliest possible member of an actual extremal run: the finite primality scan excludes starts ≤506 directly, checking through 506+252·14. Any two distinct actual extremal runs are disjoint, since a union of overlapping runs would be a longer cap-14 run. In the finite wheel search, every positive displacement from the forced phases is already larger than a template diameter.

Write D=dx+Mk, with 0≤dx<M the given phase difference. Precombine the exact permissible k residues at 101,107,103,113, scan only those four-prime progressions up to the proposed bound, and apply the remaining difference-set masks. There are 60,329 pair/displacement candidates through the four-prime front under the bound minimum+10, of which precisely the two listed above survive. This applies [the cap-10 pair sieve](https://github.com/eliottcassidy2000/math/blob/32471689ed76646b647b6884dc6b02e6306563ff/research/gilbreath-gap-ten-extremal-run-pair-and-triple-separation.md) at the next larger template family while retaining the actual end coordinates; reflection need not preserve start distance when the two diameters differ.

## Replay (JavaScript)

```js
function winners14(){
const Q=Array.from({length:507},(_,i)=>i).filter(p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d));
const base=Q.filter(p=>p<=13),M=base.reduce((a,b)=>a*b),H=14,N=253, mark=new Uint8Array(M);
for(const p of base)for(let x=0;x<M;x+=p)mark[x]=1;
let start=0,prev=1;
for(let x=2;x<=M+1;x++)if(!mark[x%M]){if(x-prev>H){start=x;break;}prev=x;}
const B=new Map();let v=[];
const save=()=>{if(v.length>=N){let s=v.map(x=>x-v[0]);B.set(s.join(),s);}v=[];};
for(let x=start;x<start+M;x++)if(!mark[x%M]){if(v.length&&x-v.at(-1)>H)save();v.push(x);}save();
const Z=new Map(),seen=new Set();
function go(v,i){if(v.length<N)return;const k=v.join()+":"+i;if(seen.has(k))return;seen.add(k);
while(Q[i]<=v.length){const p=Q[i++],cnt=new Uint16Array(p);for(let x of v)cnt[x%p]++;
if(cnt.includes(0))continue;
for(let r=0;r<p;r++){if(v.length-cnt[r]<N)continue;let b=[];const save=()=>{if(b.length>=N)go(b.map(x=>x-b[0]),i);b=[];};for(let x of v)if(x%p!==r){if(b.length&&x-b.at(-1)>H)save();b.push(x);}save();}return;}
if(v.length!==N)throw Error("ceiling "+v.length);Z.set(v.join(),v);
}
for(let b of B.values())go(b,base.length);
const V=[...Z.values()].sort((a,b)=>{for(let i=0;i<a.length;i++)if(a[i]!==b[i])return a[i]-b[i];return 0;});
return {V,Q};
}
function pair14(V,Q,K,bound=null,same=false){
const P=Q.filter(p=>p>89), A=V.map(v=>P.map(p=>{let w=new Uint8Array(p);for(const t of v)w[(p-t%p)%p]=1;return Array.from({length:p},(_,i)=>i).filter(i=>!w[i]);}));
const addr=[];let M;
for(const v of V){let a=0n;M=1n;for(const p of Q.filter(p=>p<=89)){const f=BigInt(p),S=new Set(v.map(t=>(p-t%p)%p));const u=Array.from({length:p},(_,j)=>j).filter(j=>!S.has(j));if(u.length!==1)throw Error("address");let k=0n;while((a+k*M)%f!==BigInt(u[0]))k++;a+=k*M;M*=f;}addr.push(a);}
const pre=[101,107,103,113].map(p=>P.indexOf(p));
const cost=P.map((p,l)=>Math.max(...A.map(a=>a[l].length))**2/p);
const tail=P.map((p,l)=>l).filter(l=>!pre.includes(l)).sort((i,j)=>cost[i]-cost[j]);
const mm=P.map(p=>Number(M%BigInt(p)));
let best=bound,W=[],n=0,passed=0;
for(let i=0;i<V.length;i++)for(let j=0;j<V.length;j++){
 if(same&&i!==j)continue; const dx=(addr[j]-addr[i]+M)%M, dr=P.map(p=>Number(dx%BigInt(p))), masks=[];
 function mask(l){if(masks[l])return masks[l];const p=P[l],G=new Uint8Array(p);if(A[i][l].length+A[j][l].length>p)G.fill(1);
 else for(const a of A[i][l])for(const b of A[j][l])G[(b-a+p)%p]=1;
 return masks[l]=G;}
 let S=[0],per=1;
 for(const l of pre){const N=[],p=P[l],G=mask(l);for(let a of S)for(let k=0;k<p;k++){let z=a+k*per;if(G[(dr[l]+mm[l]*(z%p))%p])N.push(z);}S=N;per*=p;}
 let lim=best===null?K:Math.min(K,Number((best-dx)/M));if(lim<0)continue;
 for(let b=0;b<=lim;b+=per)for(const a of S){const k=b+a;if(k>lim||i===j&&!k)continue;n++;
 let ok=true;for(const l of tail){const p=P[l];if(!mask(l)[(dr[l]+mm[l]*(k%p))%p]){ok=false;break;}}
 if(!ok)continue;passed++;const D=dx+BigInt(k)*M;
 
 if(best===null||D<=best)W.push([i,j,k,String(D)]);
 }
}
return {M:String(M),addr:addr.map(String),best:best===null?null:String(best),W,n,passed};}
const {V,Q}=winners14();
if(V.length!==66||V.filter(v=>v.at(-1)===1790).length!==14)throw Error("geometry");
const d=1089641354074891458532678102420100564818040n;
const near=pair14(V,Q,45843460,d+10n);
if(near.n!==60329||JSON.stringify(near.W)!==JSON.stringify([[6,44,45843459,String(d)],[8,24,45843459,String(d+10n)]]))throw Error("spacing");
const repeat=pair14(V,Q,2e9,2_000_000_000n*BigInt(near.M),true);
if(repeat.W.length)throw Error("same-template spacing");
const primes=Array.from({length:4035},(_,x)=>x).filter(p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d));
let len=0,prev=-100,start=0,m=0;
for(const q of primes){if(q-prev>14){start=q;len=0;}len++;prev=q;if(start<=506)m=Math.max(m,len);}
if(m!==99)throw Error("small start");
console.log(near.W,repeat.n,m);
```

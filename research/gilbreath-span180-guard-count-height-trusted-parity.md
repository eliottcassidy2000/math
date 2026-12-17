# Two span-180 witnesses reverse the guard-height ranking

Take the [two actual five-bit span-180 witnesses](https://github.com/eliottcassidy2000/math/blob/be6970c50fcdb824089821d5f0a0a62b6d0d18a8/research/littlewood-gilbreath-actual-span180-optimum-and-span324-all-phase-exclusion.md) as given. Trust parity: odd offsets are automatically composite, so the paid guards cover unlisted even offsets. An ordinary guard certificate needs one distinct prime divisor per hole; a certificate surviving one erased **odd** guard needs two.

| Start | Divisors required per hole | Minimum guards | Minimum largest guard | All smallest banks | Smallest banks at minimum height |
|---:|---:|---:|---:|---:|---:|
| 26,159,526,092,417 | 1 | 26 | 2,378,273 | 63,700,992 | 124,416 |
| 57,115,050,239,237 | 1 | 28 | 852,613 | 322,486,272 | 20,736 |
| 26,159,526,092,417 | 2 | 80 | 8,719,842,030,841 | 38,999,023,360,671,744 | 38,999,023,360,671,744 |
| 57,115,050,239,237 | 2 | 82 | 19,038,350,079,799 | 1,444,408,272,617,472 | 1,444,408,272,617,472 |

The first witness always needs fewer guards. The second, however, is cheaper by guard height with no erasure; the comparison reverses under one erasure. For each of these four optimization problems the count and height minima are compatible. These rankings concern guarding the known holes, not searching for primes or optimizing over all later witnesses.

## Exact reduction

For t required divisors, the least largest guard is the largest t-th smallest divisor over all holes. Retaining all eligible divisors below that level suffices; no smaller level can cover the constraining hole. To minimize the count at that cap or without a cap, factor every even hole and separate shared factors (occurring at least twice) from private factors. For each subset of shared factors, a hole with k selected divisors has a local demand max(0,t−k) that must be met by private factors. These private choices are disjoint across holes, so their costs sum and the number of minimum completions is the product of the corresponding binomial counts. If fewer than t factors are available overall at a hole reject; if exactly t are available, all its shared factors are forced. At most 19 shared factors remain in these instances. Thus the finite replay enumerates only subsets of shared primes, never the much larger set of full certificates.

```js
function opt(F,t,cap=Infinity){
const Fs=F.map(([i,ps])=>[i,ps.filter(p=>p<=cap)]); if(Fs.some(([i,ps])=>ps.length<t))return [Infinity,0];
const occ=new Map;for(const [,ps]of Fs)for(const p of ps)occ.set(p,(occ.get(p)??0)+1);
const shared=[...occ].filter(([p,n])=>n>1).map(([p])=>p).sort((a,b)=>a-b),H=Fs.map(([i,ps])=>[i,ps.filter(p=>occ.get(p)>1),ps.filter(p=>occ.get(p)===1)]);
const forced=new Set(H.filter(([i,s,P])=>s.length+P.length===t).flatMap(([i,s])=>s));
const sp=shared.filter(p=>!forced.has(p));let best=Infinity,ways=0n;
const comb=(n,k)=>{let q=1n;for(let j=1;j<=k;j++)q=q*BigInt(n-j+1)/BigInt(j);return q};
const masks=H.map(([i,s,P])=>[s.filter(p=>forced.has(p)).length,s.reduce((m,p)=>m|(sp.includes(p)?1<<sp.indexOf(p):0),0),P.length]);
if(sp.length>26)throw Error(sp.length);
const pop=(v)=>{v-=v>>>1&0x55555555;v=(v&0x33333333)+(v>>>2&0x33333333);return((v+(v>>>4)&0xf0f0f0f)*0x1010101)>>>24;};
for(let M=0;M<1<<sp.length;M++){let c=forced.size+pop(M);if(c>best)continue;let ok=true;for(const [k,m,n] of masks){let x=Math.max(0,t-k-pop(m&M));if(x>n){ok=false;break;}c+=x;if(c>best){ok=false;break}}if(ok){if(c<best){best=c;ways=0n;}let w=1n;for(const [k,m,n]of masks)w*=comb(n,Math.max(0,t-k-pop(m&M)));ways+=w}}
return [best,String(ways)]
}
function factor(n){const fs=[];for(let p=2;p*p<=n;p+=(p===2?1:2))if(n%p===0){fs.push(p);while(n%p===0)n/=p;}if(n>1)fs.push(n);return fs;}
const T=[[26159526092417,[0,2,12,20,86,90,92,102,174,176,180]],[57115050239237,[0,2,12,84,86,90,92,102,110,176,180]]];
const expected=[[26,2378273,"63700992","124416"],[80,8719842030841,"38999023360671744","38999023360671744"],[28,852613,"322486272","20736"],[82,19038350079799,"1444408272617472","1444408272617472"]];
let row=0;
for(const [n,A] of T){
 const X=Array.from({length:91},(_,i)=>2*i).filter(i=>!A.includes(i)).map(i=>[i,factor(n+i)]);
 for(const t of [1,2]){
  const cap=Math.max(...X.map(([i,ps])=>ps[t-1]??Infinity));
  const a=opt(X,t), b=opt(X,t,cap);
  if(a[0]!==b[0]||[a[0],cap,a[1],b[1]].join()!==expected[row++].join())throw Error("cover replay");
 }
}
```

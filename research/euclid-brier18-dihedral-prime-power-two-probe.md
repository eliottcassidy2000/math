# All 1,920 classes in the 18-guard signed dihedral closure avoid prime powers

For the four [18-guard base templates](https://github.com/eliottcassidy2000/math/blob/12b88b5cb4d0e346ff2513354888aa71ec283425/research/gauss-brier240-one-rephase-eighteen.md), take the [1,920-class closure](https://github.com/eliottcassidy2000/math/blob/9dc1d36440f667a7e5182d2b6a2812ea84fde625/research/brier240-dihedral-closure-and-exact-coefficient-height.md) under the componentwise unit transformations k -> ±2^t k^{±1}, using the existing guard product. In every positive representative of every class, all four rays |k−2^n|, k+2^n, k·2^n−1 and k·2^n+1 avoid prime powers for n≥1. This is not a claim about the larger closure under independent admissible sign switches, or unrestricted optimal templates.

[Cauchy's single-probe test](https://github.com/eliottcassidy2000/math/blob/e8df046d810a231c985a854da1fb69d1cf87ba7e/research/cauchy-brier240-19-prime-progressions-no-signed-prime-powers.md) extends from a base template to 1,520 classes using the sixteen existing guards ≤1321. The other 400 have 768 signed candidate cases where every one of those available probes separately allows a power. Yet two probes always contradict each other. No new modulus or congruence on k is used.

At a doubly guarded phase, two different primes already divide the value. At a singly guarded phase let q be the sole divisor, so the prospective equality requires q^j, possibly with a minus sign on the additive rays. For each remaining small guard p, the first power giving the requested residue, if it exists, specifies j modulo the order of q modulo p. Two such phase conditions contradict whenever they disagree modulo the gcd of their periods. Testing phases modulo 240 suffices since the doubling period of every guard divides 240. Every n≥1 is included (phase zero means positive multiples of 240).

Example: use minus phases (7,15,47,18) for (257,97,673,61681), then replace k by −k^{-1} in the guard register. At phase 14 on k·2^n−1, the only possible base is 7. All small probes separately allow the hypothesis. Modulo 5 the value is 1, requiring j=0 mod 4; modulo 17 the value is 14=7^11 and requires j=11 mod 16. These cannot hold together. The physical modulus is not the same as the clock that determines whether two readings agree.

## Exact replay (JavaScript)

```js
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]],B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]];

const mod=(a,p)=>(a%p+p)%p;
const rows=A.filter(x=>x[0]!==61681);
const ds=[16,48,48,40],ps=[257,97,673,61681];
const form=v=>rows.concat(ds.map((d,i)=>[ps[i],d,v[i],(v[i]+d/2)%d]));
const variants=[[7,15,47,18],[7,47,15,18],[15,23,39,18],[15,39,23,18]];
const prime= form(variants[0]).map(x=>x[0]), small=prime.filter(p=>p<=1321);
function pow2(n,p){let a=2n,b=1n,m=BigInt(p);for(;n;n>>=1,a=a*a%m)if(n&1)b=b*a%m;return Number(b);}
const V=form(variants[0]).map(([p,d])=>Array.from({length:240},(_,n)=>pow2(n%d,p)));
const orbit=prime.map(q=>small.map(p=>{if(q===p)return null;const a=q%p,S=new Set([1]);for(let j=a;j!==1;j=j*a%p)S.add(j);return S;}));
function test(shift,flip,inv,v,all=false){
 let c=form(v).map(([p,d,r,s])=>{const exp=(r===null?s:r);return mod((r===null?-1:1)*flip*pow2(mod(shift-inv*exp,d),p),p);});
 const clauses=new Set(), counts=[0,0],fails=[]; 
 for(let u=0;u<2;u++)for(let n=0;n<240;n++)for(const s of [-1,1]){
 let k=-1;const z=prime.map((p,i)=>u?Number((BigInt(c[i])*BigInt(V[i][n])+BigInt(s+p))%BigInt(p)):mod(c[i]+s*V[i][n],p));
 for(let i=0;i<z.length;i++)if(z[i]===0){if(k!==-1){k=-2;break;}k=i;}
 if(k===-1)throw Error('hole');if(k===-2)continue;
 for(const e of (u?[1]:[1,-1])) {
 const mask=small.reduce((a,p,i)=>orbit[k][i]&&!orbit[k][i].has(mod(e*z[prime.indexOf(p)],p))?a|(1<<i):a,0);
 if(!mask){const T=small.map((p,i)=>L[k][i]?[L[k][i].get(mod(e*z[prime.indexOf(p)],p)),L[k][i].size,p]:null).filter(Boolean);
let pair=null;for(const [a,d,p] of T)for(const [b,f,r] of T)if((a-b)%gcd(d,f)!==0)pair=[p,r];
if(!pair){fails.push({u,n,s,e,q:prime[k],T});if(!all)return {fails};}else countsPair++;}
 clauses.add(mask);counts[u]++;
 }
 }
 return {counts,fails,clauses:[...clauses]};
}
const gcd=(a,b)=>b?gcd(b,a%b):a;let countsPair=0;const L=prime.map(q=>small.map(p=>{if(q===p)return null;const a=q%p,S=new Map([[1,0]]);let j=1,t=a;while(t!==1){S.set(t,j++);t=t*a%p;}return S;}));
let seen=new Set(), good=0, oneProbe=0;
for(const v of variants)for(let shift=0;shift<240;shift++)for(const flip of [-1,1])for(const inv of [-1,1]){
 const key=form(v).map(([p,d,r,s])=>mod((r===null?-1:1)*flip*pow2(mod(shift-inv*(r===null?s:r),d),p),p)).join();
 if(seen.has(key))continue;
 seen.add(key);
 const before=countsPair,z=test(shift,flip,inv,v);
 if(z.fails.length)throw Error(JSON.stringify(z.fails[0]));
 good++;
 if(countsPair===before)oneProbe++;
}
if(seen.size!==1920||good!==1920||oneProbe!==1520||countsPair!==768)throw Error("census");
console.log({classes:seen.size,good,oneProbe,twoProbeCases:countsPair});

```

## Extension to the other admissible local sign lift

The conclusion holds on all four rays for **all 3,840 classes** in [the larger 18-guard sign-lock closure](https://github.com/eliottcassidy2000/math/blob/fdf830955604d62ba56b134988146d302a7a3729/research/nemenyi-brier240-no-auxiliary-modulus-obstinate-closures.md). In the previous replay, independently allow one extra simultaneous sign flip on 61681 and 4562284561. The other local switch is already absorbed by the four base choices and the global sign. With the extra flip, 3,032 classes pass the single-probe test and 808 rely on at least one two-probe contradiction. There are 1,552 cases requiring two probes across the whole enlarged closure, counting each considered ray, phase and equality sign separately.

For a replay, change the signature to `test(shift,flip,inv,v,all=false,local=1)`. In both the `c` and `key` definitions, use `flip*([61681,4562284561].includes(p)?local:1)` instead of `flip`. Add a loop over `local` in `[-1,1]` immediately inside the `inv` loop and pass `false,local` after `v` to `test`. The final counts are `3840,3840,3032,1552`.

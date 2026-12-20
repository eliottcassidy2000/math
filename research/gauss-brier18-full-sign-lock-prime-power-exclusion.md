# The full signed 18-guard closure avoids prime powers on all four rays

Combine the [eight admissible local sign lifts](https://github.com/eliottcassidy2000/math/blob/95dbc7dc86817f4e04a965cc5b91f83b546a16d4/research/gauss-brier18-sign-lock-four-mask-noise.md) with [Euclid's paired-exponent consistency test](https://github.com/eliottcassidy2000/math/blob/c194e4ed6187fcd5d17d44979d1349ffb1b32976/research/euclid-brier18-dihedral-prime-power-two-probe.md). Close the four optimal one-rephase templates under admissible local sign flips, common translation, and simultaneous inversion. Exactly **3,840** CRT classes result. In each class and for all n≥1, none of |k−2^n|, k+2^n, k·2^n−1, k·2^n+1 is a prime power. No auxiliary modulus. This result does not classify the 19-guard family, unrestricted phase optima, or other periods.

At a singly guarded phase the sole guard q specifies the only hypothetical base. At a second guard p, the value must be a power of q, with both signs tested for the absolute difference. If no such power exists this rejects the hypothesis directly. If it exists, read its exponent modulo ord_p(q). Two such classes disagree precisely when their values differ modulo the gcd of the orders. The replay uses only guards ≤1321 as probes. Single probes suffice in 3,032 classes; the other 808 classes have 1,552 candidate cases requiring a pair. Phase zero means positive multiples of 240.

```js
const run=()=>{const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]],B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]];

const mod=(a,p)=>(a%p+p)%p;
const rows=A.filter(x=>x[0]!==61681);
const ds=[16,48,48,40],ps=[257,97,673,61681];
const form=v=>rows.concat(ds.map((d,i)=>[ps[i],d,v[i],(v[i]+d/2)%d]));
const variants=[[7,15,47,18],[7,47,15,18],[15,23,39,18],[15,39,23,18]];
const prime= form(variants[0]).map(x=>x[0]), small=prime.filter(p=>p<=1321);
function pow2(n,p){let a=2n,b=1n,m=BigInt(p);for(;n;n>>=1,a=a*a%m)if(n&1)b=b*a%m;return Number(b);}
const V=form(variants[0]).map(([p,d])=>Array.from({length:240},(_,n)=>pow2(n%d,p)));
const orbit=prime.map(q=>small.map(p=>{if(q===p)return null;const a=q%p,S=new Set([1]);for(let j=a;j!==1;j=j*a%p)S.add(j);return S;}));
function test(shift,flip,inv,v,all=false,c=null){
 c=c??form(v).map(([p,d,r,s])=>{const exp=(r===null?s:r);return mod((r===null?-1:1)*flip*pow2(mod(shift-inv*exp,d),p),p);});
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
let seen=new Set(), oneProbe=0, countFail=0,firstFail=null,good=0;
const locks=[0,8191,114688,122879,139264,147455,253952,262143];
for(const v of variants)for(const lock of locks)for(let shift=0;shift<240;shift++)for(const inv of [-1,1]){
 const c=form(v).map(([p,d,r,s],i)=>mod((r===null?-1:1)*(lock>>i&1?-1:1)*pow2(mod(shift-inv*(r===null?s:r),d),p),p));
 const key=c.join();if(seen.has(key))continue;seen.add(key);
 const before=countsPair,z=test(shift,1,inv,v,true,c);
 if(z.fails.length){countFail++;firstFail??={v,lock,shift,inv,...z.fails[0]};}
 else {good++;if(countsPair===before)oneProbe++;}
}
return {classes:seen.size,good,countFail,oneProbe,twoProbeCases:countsPair,firstFail};
};
if(JSON.stringify(run())!=="{\"classes\":3840,\"good\":3840,\"countFail\":0,\"oneProbe\":3032,\"twoProbeCases\":1552,\"firstFail\":null}")throw Error("closure census");
```

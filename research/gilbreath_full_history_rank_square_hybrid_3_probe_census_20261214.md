# The complete rank window supplies a stopping point for direct square tests

The [full-history scan through 100 million](https://github.com/eliottcassidy2000/math/blob/de5bf637a2915844032184574e163e302fba4820/research/gilbreath_sparse_lucas_binary_tail_actual_hot_census_100million_20261214.md) found 906 actual hot candidates invisible to every odd label in the bank of 1,000 prime launches in each direction. A [direct square fallback](https://github.com/eliottcassidy2000/math/blob/28ddd142c7e34e92930aeafae9caab43af9f75e4/research/gilbreath_actual_hot_rough_marks_fermat_square_certificates_20261214.md) extends to all 906. At most 25 parity-compatible Fermat centers are needed before the first success. Filtering candidate centers by square residues modulo 3,5,7,11,13 reduces this to **at most three actual integer square probes**; 871 use just one, 32 use two, and three use three. Residue checks are separate work. No anchor from outside the window and no factor-dependent choice of tests is used. This is a finite 100-million result, not a uniform bound of three.

## A factor-or-square stopping rule, independent of the fold

Let n be an odd candidate in a contiguous odd-label interval [L,U]. Put I=max(n−L,U−n)/2. Every odd composite n has a nearest sharing odd label at n−2q or n+2q, where q is its least prime factor. At least one of these lies in the interval when q≤I. If no sharing with a **proper** factor occurs there, then on the composite hypothesis q>I. When I²≥n, no additional probes are needed; every composite would already have a sharing witness. When I³≥n and I²<n, the composite must be a semiprime qr and its midpoint (q+r)/2 is strictly less than
```
B(n,I)=(I+n/I)/2.
```
This uses the strictly decreasing function q↦q+n/q on q<√n, and it covers squares as well. Test all parity-compatible Fermat centers a from the first permissible integer m≥√n with a<B(n,I). The number to test before modular filtering is at most max(0,ceil((I²+n−2Im)/(4I))). A true square deficit a²−n=b² gives the proper factor a−b if a−b>1. If it has no proper factor from the whole interval and this **entire** bounded square search fails, n is prime. Neither an incomplete bank nor a prematurely stopped search has that implication. Equivalently, the whole interval's shared-factor operation is trial division through I on odd n, since gcd(n,n±2j)=gcd(n,j); a sparse rank bank cannot be treated as this stronger test.

For each odd small modulus ℓ, reject a unless a²−n is a square residue, including zero. If ℓ is prime and n is a unit, the number of surviving center residues is (ℓ+χ_ℓ(n))/2: the equation (a−b)(a+b)=n has ℓ−1 solutions in ordered pairs, of which 1+χ_ℓ(n) have b=0. If ℓ divides n, every center survives that modulus. The five-modulus test is exact, not a probabilistic shortcut. It drops no actual factor witness.

## Exact counts on the full-history scan

Use the source's bank convention [p_(i−1000),p_(i+1001)], including the final outgoing gap. Keep the one-short reserve and the paid true successor. The 5,874,552 targets give 843,014 with I²<n, the only ones for which the local interval can fail on size grounds. All those potential exceptions satisfy I³>n. Their **endpoint-derived** budgets are at most 54 parity-compatible centers, independent of actual factorization. Of them exactly 906 fail the full bank. Their cumulative counts are:

| Budget | Parity-compatible centers | Square probes after the five-modulus filter |
|---:|---:|---:|
| 1 | 441 | 871 |
| 2 | 565 | 903 |
| 4 | 688 | 906 |
| 8 | 828 | 906 |
| 16 | 897 | 906 |
| 32 | 906 | 906 |

The filtered maximum is 3, verified directly. The original unadjusted first ceil-sqrt test passes 339 of the 906, including 10 prime squares. The deepest rank failure, 99,605,477=9859·10103 at rank clearance 1,109, takes just one test; the longest unfiltered sequence is instead 25 centers for 99,003,857=9011·10987 at rank clearance 1,001, with only one remaining after the filter. This complements the [Hart multiplier census](https://github.com/eliottcassidy2000/math/blob/d6c46ddbe1049fe416b712ebbf4f0282e52ada6c/research/gilbreath_actual_hot_hart_multiplier_square_bank_20261214.md), which is better than an unmodified scan on a different, less rough case population.

The census uses least factors only for cross-checking and measuring blind ranks. The center bound and modular filter depend only on the target and bank endpoints. Neither the finite 54 nor the observed three proves that a uniformly short certificate exists at arbitrary prime cutoffs. This classifies actual earlier hot labels in a reduced-reserve diagnostic; it does not prove that the actual successor is paid under any proposed uniform reserve.

## Replay (JavaScript)

```js

const mods=[3,5,7,11,13], qr=mods.map(d=>Array.from({length:d},(_,j)=>Number(Array.from({length:d},(_,k)=>(k*k)%d).includes(j))));
function fitted(n,m,j){let s=0;for(let x=m;x<=j;x+=2){const y=x*x-n;if(mods.every((d,i)=>qr[i][y%d]))s++;}return s;}
function scan(N,dense=false){
 const limit=N+25000, comp=new Uint8Array((limit>>>4)+1),ps=[2];
 function marked(p){return comp[p>>>4]>>(p>>>1&7)&1;}
 for(let p=3;p*p<limit;p+=2)if(!marked(p))for(let j=p*p;j<limit;j+=2*p)comp[j>>>4]|=1<<(j>>>1&7);
 for(let p=3;p<limit;p+=2)if(!marked(p))ps.push(p);
 const nd=ps.findIndex(p=>p>N),G=new Uint16Array(ps.length);
 for(let i=2;i<ps.length;i++)G[i]=(ps[i]-ps[i-1])/2;
 function fac(n){for(let j=1;j<ps.length&&ps[j]*ps[j]<=n;j++)if(n%ps[j]===0)return ps[j];throw Error("not composite "+n);}
 let d=new Uint16Array(4096),t=d.slice(),cut=0,maxCut=0,steps=0,lucas=0,launches=0,hot=0,best=null,check=[];
 let rank=[0,0,0,0,0,0,0,0,0,0,0],Kset=[1,4,10,20,40,100,200,300,500,750,1000],fixture=[],records=[],squares=0,bestSquare=null,buckets=Array(11).fill(0),wheelBuckets=Array(11).fill(0),worst=null,roughWorst=null,bmax=null,possible=0,plain=0,sq=0,worstWheel=0,focus=[];
 function upper(x){let a=0,b=ps.length;while(a<b){const m=(a+b)>>1;if(ps[m]<=x)a=m+1;else b=m;}return a;}
 for(let i=2;i<nd;i++){
  const p=ps[i],g=G[i+1],k=i-1;t[0]=G[i];let u=t[0]>1?1:0;
  for(let j=1;j<k&&(j<=cut||t[j-1]>1);j++){
   if(j>=t.length){const a=new Uint16Array(2*t.length);a.set(t);t=a;}
   let v=0;if(j<=cut)v=d[j-1];else{const a=j-1;for(let s=a;;s=(s-1)&a){v^=G[i-1-s]&1;lucas++;if(!s)break;}}
   t[j]=Math.abs(t[j-1]-v);if(t[j]>1)u=j+1;steps++;
  }
  const old=d;d=t;t=old;cut=u;maxCut=Math.max(maxCut,u);
  if(dense){
   const v=[G[i]];let ix=v[0]>1?1:0;
   for(let j=0;j<check.length;j++){v.push(Math.abs(v[j]-check[j]));if(v[j+1]>1)ix=j+2;}
   check=v;if(ix!==u||v.slice(0,u).some((a,j)=>a!==d[j]))throw Error("dense comparison");
  }
  let R=0;for(let j=0;j<u;j++)R=Math.max(d[j],R-d[j]);
  if(!R||g<=1)continue;
  function F(a){for(let j=0;j<u;j++)a=Math.abs(a-d[j]);return a;}
  const paid=F(g);if(paid>=R)continue;launches++;
  const L=ps[i-1000], U=ps[i+1001];
  for(let a=1;a<g;a++){
   const h=F(a);if(h<R)continue;hot++;
   if(L===undefined||U===undefined)continue;
   const n=p+2*a,I=Math.max(n-L,U-n)/2;
   if(I*I>=n)continue;
   if(I*I*I<=n)throw Error("cube threshold");
   let m=Math.ceil(Math.sqrt(n)); if((m&1)!==(n%4===1?1:0))m++;
   const bound=Math.max(0,Math.ceil((I*I+n-2*I*m)/(4*I)));
   possible++; if(bound>(bmax?.bound??-1))bmax={n,p,g,bound};
   const q=fac(n); if(q<=I)continue;
   const r=n/q; if(marked(r))throw Error("not semiprime");
   const K=Math.min(i-upper(n-2*q),upper(n+2*q-1)-i-2);
   if(K<1000)throw Error("rank mismatch");
   const j=(q+r)/2;if(!Number.isInteger(j)||j<m||(j-m)%2)throw Error("midpoint");
   const steps=(j-m)/2+1;if(steps>bound)throw Error("bound");
   const f=fitted(n,m,j);
   const hs=[1,2,4,8,16,32,64,128,256,512,1024];
   for(let u=0;u<hs.length;u++){if(steps<=hs[u])buckets[u]++;if(f<=hs[u])wheelBuckets[u]++;}
   if(Math.ceil(Math.sqrt(n))===j)plain++;if(q===r)sq++;worstWheel=Math.max(worstWheel,f);
   const row={n,p,g,q,r,K,steps,bound,f};
   if(steps>(worst?.steps??-1))worst=row;if(K>(roughWorst?.K??-1))roughWorst=row;if(K>=1090)focus.push(row);
  }
 }
 return {N,nd,maxCut,steps,lucas,launches,hot,rank,Kset,best,fixture,squares,bestSquare,buckets,wheelBuckets,worst,roughWorst,bmax,possible,plain,sq,worstWheel,focus};
}

const a=scan(100000000);
if(a.hot!==5874552||a.buckets.slice(0,6).join()!=='441,565,688,828,897,906'||a.wheelBuckets.slice(0,3).join()!=='871,903,906'||a.worstWheel!==3||a.worst.steps!==25||a.bmax.bound!==54||a.possible!==843014)throw Error('census');
console.log({hot:a.hot,buckets:a.buckets,wheel:a.wheelBuckets,worst:a.worst,roughWorst:a.roughWorst,bmax:a.bmax,possible:a.possible,plain:a.plain,sq:a.sq,worstWheel:a.worstWheel,focus:a.focus});
```

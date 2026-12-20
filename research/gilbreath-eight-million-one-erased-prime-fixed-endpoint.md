# Every single erased prime is harmless at the fixed eight-million endpoint

The [optimal eight-prime final-prefix certificate](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md) establishes the uncorrupted result without a supplied endpoint. Its robust version has a new exact upper at a different, explicitly marked scope: hold the endpoints at 3 and 148,948,157, keep the 8,388,608 original parity-preserving half-gap bands, and test divisibility by **all primes** (with the usual exception for the prime itself), omitting any one test p. Every allowed tape still reaches a binary row 174. This does not yet bound the size of a sparse robust bank, or remove the fixed-endpoint assumption.

The key is to avoid a separate huge replay for every erased prime. A tape under this erased-test model consists of actual odd primes and possibly powers p^k, k≥2. A marked endpoint fixes the total number of entries, so the number of actual primes skipped equals the number of inserted powers. Below the endpoint p can contribute at most 16 powers; only 1458 primes can contribute any.

## A short-block lemma

Write P_i for the actual primes in the marked interval, C_i the candidate tape. Fix p and let L be its number of available powers. If C_i=P_j is an actual prime, then |i−j|≤L: the difference of index counts is precisely omissions minus insertions. If C_i is a power between P_j and P_{j+1}, its position i differs from j by at most L+1.

A maximal deviation block lies between equal marked positions C_i=P_i. It must contain an inserted power, otherwise the same number of selected genuine primes between its fixed endpoints forces the actual tape. At most 3L of its consecutive candidate gaps are exceptional: at most 2L touch an inserted power, and at most L skip an original prime while joining two genuine primes. The remaining stretches join consecutive genuine primes with a constant nonzero index shift of magnitude at most L. Their gap-band labels match the actual labels at that shift, because the two-value bands are disjoint. Let R_L bound the maximum length of a run of agreeing coarse labels at any shift 1,…,L. Each of the at most 3L+1 stretches has length ≤R_L. Hence the whole block has at most 3L+(3L+1)R_L gaps. It is contained inside radius
[
H=3L+(3L+1)R_L+L+2
]
around some original insertion location j. The extra L+2 covers the displacement of the power and endpoint conventions. Add a 174-gap collar to each such interval and merge overlaps. The boundaries outside the padded intervals are forced equal to the actual primes, and every row-174 input window meeting a deviation lies entirely inside one padded interval.

Here the exact longest shifted-label runs for shifts 1 through 16 are
```
5,6,7,7,7,7,8,7,6,9,7,8,7,7,7,10
```
so the largest required H is just 556. This is a discrete named-address separation, not a density approximation.

## Exact census

For each erased p, build local forward graphs using only actual primes and its powers; backward prune from the forced closing prime. Enumerate the surviving local tapes. The replay returns 1611 padded clusters, 73 clusters admitting any deviation, and 75 nonactual local paths overall. The largest local path family has four paths (p=17, first cluster). No nonactual path has a nonbinary row-174 cell. Thus every product of the separated cluster options is safe, since a row-174 window cannot straddle deviations from two distinct padded clusters. All bands retain their parity. Using the established actual binary row, the subsequent leading ones follow by the XOR identity.

This is a constructive transfer of the Young/Ferrers first-hit boundary to a whole-prime erasure, a finite shift-register match bound from cellular automata, and the distinction between a prime's support and its integral multiplicity in the divisor-board/absolute comparison program. Here the powers are kept individually, not replaced by the erased prime's label.

## Executable replay

```js
const result=(()=>{
const N=8388608,limit=150000000,S=new Uint8Array((limit>>1)+1),P=new Int32Array(N+1);let j=0;
for(let p=3;p<limit&&j<P.length;p+=2)if(!S[p>>1]){P[j++]=p;if(p*p<limit)for(let v=p*p;v<limit;v+=2*p)S[v>>1]=1;}
if(j!==P.length)throw Error("sieve");
const bound=x=>x<3?x:3+4*((x-3)>>2)+((x-3)&1);
const raw=k=>(P[k+1]-P[k])/2, allowed=(k,x,y)=>{let g=(y-x)/2,h=raw(k),l=bound(h);return g===l||(h>=3&&g===l+2);};
const L=new Uint8Array(N);for(let k=0;k<N;k++)L[k]=bound(raw(k));const R=[];for(let h=1;h<=16;h++){let c=0,b=0;for(let i=h;i<N;i++){c=L[i]===L[i-h]?c+1:0;if(c>b)b=c;}R.push(b);}
let groups=0,clusters=0,liveClusters=0,altPaths=0,maxPaths=0,maxH=0,bad=[],worlds=[];
for(let z=0;z<P.length&&P[z]*P[z]<P[N];z++){
 const p=P[z],powers=[],loc=[];for(let c=p*p;c<P[N];c*=p){powers.push(c);let a=0,b=N;while(b-a>1){let m=(a+b)>>1;if(P[m]<c)a=m;else b=m;}loc.push(a);}
 const k=powers.length,r=Math.max(...R.slice(0,k)),H=3*k+(3*k+1)*r+k+2;maxH=Math.max(maxH,H);groups++;
 let windows=[];const pad=H+174;
 for(const a of loc){const lo=Math.max(0,a-pad),hi=Math.min(N,a+pad+1),last=windows.at(-1);if(last&&lo<=last[1])last[1]=Math.max(last[1],hi);else windows.push([lo,hi]);}
 const pow=new Set(powers),ok=v=>v>=3&&v<=P[N]&&(!S[v>>1]||pow.has(v));
 for(const [a,b] of windows){clusters++;let layers=[[P[a]]];
  for(let i=a;i<b;i++){const h=raw(i),l=L[i],next=new Set;for(const v of layers.at(-1))for(const g of h<3?[l]:[l,l+2])if(ok(v+2*g))next.add(v+2*g);layers.push([...next]);}
  layers[b-a]=[P[b]];let live=new Set([P[b]]);for(let i=b-1;i>=a;i--){const h=raw(i),l=L[i],w=layers[i-a].filter(v=>live.has(v+2*l)||(h>=3&&live.has(v+2*l+4)));if(!w.length)throw Error("empty");layers[i-a]=w;live=new Set(w);}
  if(layers.every(x=>x.length===1))continue;liveClusters++;
  let paths=0,x=new Uint8Array(b-a),row=x.slice();
  function dfs(i,v,changed){
   if(i===b){paths++;if(paths>10000)throw Error("too many paths");if(!changed)return;altPaths++;row.set(x);const n=row.length;for(let t=1;t<=174;t++)for(let j=0;j<n-t;j++)row[j]=Math.abs(row[j]-row[j+1]);for(let j=0;j<n-174;j++)if(row[j]>1)bad.push({p,a,b,j:a+j,h:row[j]});return;}
   const h=raw(i),l=L[i];for(const g of h<3?[l]:[l,l+2])if(layers[i-a+1].includes(v+2*g)){x[i-a]=g;dfs(i+1,v+2*g,changed||g!==h);}
  }
  dfs(a,P[a],false);maxPaths=Math.max(maxPaths,paths);worlds.push([p,a,b,paths]);
 }
}
return {N,R,groups,clusters,liveClusters,altPaths,maxPaths,maxH,bad,worlds};})();
if(result.N!==8388608||String(result.R)!=="5,6,7,7,7,7,8,7,6,9,7,8,7,7,7,10" ||
 result.groups!==1458||result.clusters!==1611||result.liveClusters!==73||
 result.altPaths!==75||result.maxPaths!==4||result.maxH!==556||result.bad.length)
 throw Error("census");
```

[Adjacent-edit erasure lower bound](https://github.com/eliottcassidy2000/math/blob/d9c85f72ec0d735bd7435368105858b4253fceb3/research/euler-row174-adjacent-witness-one-erasure-eighteen.md) · [Actual sharp row 174](https://github.com/eliottcassidy2000/math/blob/9bef9ff49c312fbaa488237aedb1c9789fa2ebf4/research/euclid-gilbreath-eight-million-actual-sharp-row174.md)

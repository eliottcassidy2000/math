# Exact wheel ceilings for depth-two divisible runs

Let the input be the consecutive prime half-gaps, bounded by $h$ on the base of the run. At depth two, count consecutive entries divisible by $q$, **including zero**. For starts above 220 the following ceilings are unconditional; they are exact over all-prime-admissible tuples. A separate consecutive-prime sieve gives the observed maxima through 20,000,000.

| Half-gap cap $h$ | Wheel ceiling, $q=2$ | Actual through 20M | Wheel ceiling, $q=3$ | Actual through 20M |
|---:|---:|---:|---:|---:|
| 2 | 3 | 3 | 3 | 3 |
| 3 | 5 | 5 | 3 | 3 |
| 4 | 10 | 7 | 10 | 7 |
| 5 | 26 | 12 | 29 | 9 |
| 6 | 40 | 12 | 30 | 10 |

The four claims of attainment in the first two rows are unconditional. The first cap-two witness starts at 16057 and ends at 16073. At cap three the parity witness starts at 344231 and ends at 344269; the mod-three witness starts at 1481 and ends at 1499. At cap four a length-seven witness for both tests starts at 55793 and ends at 55843.

## Why the cutoff can work one row deeper

The [depth-one wheel](https://github.com/eliottcassidy2000/math/blob/ef6635564cb07af403983e4c193bf6d2eefee04e/research/littlewood-gilbreath-divisible-rail-sharp-wheel-cutoffs.md) turns a run into a single residue class of base half-gaps. At depth two, only their adjacent **absolute differences** must share a residue. Retain the last half-gap and the common residue of the first differences in the path state. At the next position the path extends iff the new first difference has that residue. The cap-four extremal tuple has base half-gaps $2,3,4,3,2,1,2,3,4,3,2,1$: the raw gaps have several residues, even though the second differences are all zero. Thus the underlying wheel should use unscaled half-offsets, not assume a single underlying residue rail.

Write the prime positions as $x+2u$. The omitted residue of each odd prime through 19 can be translated to zero simultaneously by CRT. Every allowed path lies in a component of the repeated unit wheel cut at distances greater than $h$; deleting sites cannot cross a cut. Compute the longest allowed path in each piece by dynamic programming, including the possibility of skipping a surviving site. Test the maximizing path against each larger prime up to its number of sites. If it hits every class at some prime $p$, branch on the omitted class, deleting it from the **entire parent piece**, not merely the maximizing path. Re-cut and recompute. A valid shorter path cannot be lost. All test primes are below 220 (the largest initial component has 214 sites). A returned witness with fewer than $p$ sites automatically misses a class modulo $p$. Reflection normalization is safe because absolute differences and admissibility are invariant under reversing the path. This certificate neither proves prime attainment for the last three caps nor proves the unrestricted Gilbreath conjecture.

## Exact wheel replay
```js
const P=[3,5,7,11,13,17,19],W=P.reduce((a,b)=>a*b,1),C=new Uint8Array(W);for(const p of P)for(let x=0;x<W;x+=p)C[x]=1;
const U=[];for(let i=0;i<W;i++)if(!C[i])U.push(i);
function pieces(A,h){let out=[],L=[];for(const v of A){if(L.length&&v-L.at(-1)>h){out.push(L);L=[]}L.push(v)}if(L.length)out.push(L);return out;}
function runs(h){const a=U.findIndex((x,i)=>i>0&&x-U[i-1]>h);if(a<0)throw Error("no cut");
 const seq=U.slice(a).concat(U.slice(0,a).map(x=>x+W)), blocks=new Map;
 for(const L of pieces(seq,h)){const a=L.map(x=>x-L[0]),b=L.map((_,i)=>L.at(-1)-L.at(-1-i)),f=a.join(),g=b.join();
 blocks.set(f<g?f:g,f<g?a:b);}
 return [...blocks.values()].sort((a,b)=>b.length-a.length);}
function best(A,h,q){
 let memo=A.map(()=>new Map),win=[];
 function go(i,last,r){
  const key=10*last+r+1;if(memo[i].has(key))return memo[i].get(key);
  let longest=[A[i]];
  for(let j=i+1;j<A.length&&A[j]-A[i]<=h;j++){
   let g=A[j]-A[i],k=last?Math.abs(g-last)%q:-1;if(r>=0&&k!==r)continue;
   let w=go(j,g,k);if(w.length+1>longest.length)longest=[A[i],...w];
  }
  memo[i].set(key,longest);return longest;
 }
 for(let i=0;i<A.length;i++){const w=go(i,0,-1);if(w.length>win.length)win=w;}
 return win;
}
function test(h,q){
 const candidates=runs(h);if(candidates[0].length>214)throw Error('wheel cap');let win=[];
 const more=[]; for(let p=23;p<=candidates[0].length;p+=2)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d))more.push(p);
 function search(A,k){const v=best(A,h,q);if(v.length<=win.length)return;
  for(let j=k;j<more.length&&more[j]<=v.length;j++){const p=more[j];if(new Set(v.map(x=>x%p)).size<p)continue;
   for(let c=0;c<p;c++)for(const B of pieces(A.filter(x=>x%p!==c),h))if(B.length>win.length)search(B,0);
   return;
  }
  win=v;
 }
 for(const A of candidates)if(A.length>win.length)search(A,0);
 let gaps=win.slice(1).map((x,i)=>x-win[i]),d=gaps.slice(1).map((x,i)=>Math.abs(x-gaps[i])),dd=d.slice(1).map((x,i)=>Math.abs(x-d[i]));
 if(Math.max(...gaps)>h||dd.some(x=>x%q)||[...P,...more].some(p=>new Set(win.map(x=>x%p)).size===p))throw Error("witness");
 return {h,q,blocks:candidates.length,ceiling:dd.length,gaps,dd};
}
const got=[2,3,4,5,6].flatMap(h=>[2,3].map(q=>test(h,q)));
if(got.map(x=>x.ceiling).join()!=="3,3,5,3,10,10,26,29,40,30")throw Error("ceilings");
console.log(got);
```

## Actual-prime census
```js
const measured=(()=>{
const N=20000000, S=new Uint8Array(N+1);for(let p=2;p*p<=N;p++)if(!S[p])for(let x=p*p;x<=N;x+=p)S[x]=1;
let last=0,g=-1,d=-1,ix=0;
const R=Array.from({length:5},()=>Array.from({length:2},()=>[0,0,0,0]));
const ring=new Uint32Array(4096);
for(let p=3;p<=N;p+=2)if(!S[p]){
 const h=(p-last)/2,dd=Math.abs(h-g),z=Math.abs(dd-d);
 ring[ix&4095]=p;
 for(let cap=2;cap<=6;cap++)for(let k=0;k<2;k++){
   const q=k+2,a=R[cap-2][k];
   if(ix>=3&&ring[(ix-3)&4095]>220&&h<=cap&&g<=cap&&ring[(ix-2)&4095]-ring[(ix-3)&4095]<=2*cap&&z%q===0){
     a[0]++;if(a[0]>a[1]){a[1]=a[0];a[2]=ring[(ix-a[0]-2)&4095];a[3]=p;}
   }else a[0]=0;
 }
 last=p;g=h;d=dd;ix++;
}
return R.map(row=>row.map(a=>a.slice(1)));
})();
if(JSON.stringify(measured)!=="[[[3,16057,16073],[3,16057,16073]],[[5,344231,344269],[3,1481,1499]],[[7,55793,55843],[7,55793,55843]],[[12,4201,4289],[9,21557,21617]],[[12,4201,4289],[10,128939,129023]]]")throw Error("census");
```

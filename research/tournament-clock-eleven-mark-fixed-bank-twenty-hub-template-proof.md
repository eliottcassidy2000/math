# Eleven marks need twenty fixed chord reads: a hub-template proof

The [nine-site degree-three reduction](https://github.com/eliottcassidy2000/math/blob/eaef267a6861fbf66cc2fe379c6f0bde935f2715/research/tournament-clock-nine-mark-unrestricted-fixed-pair-bank-sixteen.md) and the [three-hub obstruction](https://github.com/eliottcassidy2000/math/blob/8aafbcc163c8a92b3eb37f37fda4524d4a0cc1c1/research/hardy-dark-circle-three-hub-fixed-bank-wheel-bound.md) give a small search over attachments to hubs rather than over graphs. The result is **20 fixed reads for eleven marks**, with a lower bound already on a common **20-position circle**. It independently recovers the [ten-mark eighteen-read theorem](https://github.com/eliottcassidy2000/math/blob/ef0a9f895021e2a634671da6d140aa2d48d9e95b/research/heraclitus-dark-circle-ten-mark-eighteen-fixed-two-row-census.md) using 483 attachment templates.

## Reduction valid before the finite check

It suffices to test banks with m=2n−3 edges (a smaller successful bank extends to that size). Any successful bank has minimum degree at least three and is 3-connected, by the separator reflection obstruction. Let t be the number of cubic vertices and h=n−t the number of hubs (degrees at least four). Degree sum gives t≥6. For n=9,10,11 there can therefore be at most 3,4,5 hubs. The at-most-two-hub theorem already eliminates the wheel-subcritical case with h≤2.

Every cubic edge must lie in exactly one triangle: otherwise its two endpoints as a row, with columns given by connected components of the crossing graph, supply an ambiguity (each cell at most two). It follows that the cubic-induced graph has maximum degree two. A cubic triangle component is ambiguous by putting it in one row, unless all three exterior neighbors coincide, in which case there is a cut vertex. Every longer cubic cycle has just one hub attached and is excluded by connectivity (or is itself the wheel already excluded). A singleton has three different hub neighbors. In any other cubic path component, the common hub for adjacent cubic vertices stays constant along the path, since each interior cubic vertex has only one hub neighbor. This hub touches all vertices of the path. Each endpoint attaches to one extra hub, and the two extras must be different; otherwise that path meets the rest at only two hubs.

Thus a template is just (i) a partition of t into path sizes, (ii) for each singleton an unordered three-set of hubs, and for each longer path a center hub plus an unordered pair of different extra hubs, and (iii) the graph between hubs. The endpoints of a path may be reversed and same-size path components permuted, so the extra-hub and component orders used in the code lose no graph up to relabeling. For s paths, the number of edges meeting cubic vertices is 2t+s, leaving m−2t−s edges between hubs. Reject hub degrees below four, and bound each hub degree by 2m−3t−4(h−1). No use is made of the exact shape of the physical clock in this step.

## Exact cut check and counts

A two-row cut is ambiguous if its crossing graph has more than one component and each component meets each row in at most two labels. The components themselves can be the grid columns. This sufficient test defeats **every remaining template** in the listed cases:

| n | hubs | templates (not isomorphism classes) | smallest winning shore size 3 | size 4 |
|---:|---:|---:|---:|---:|
| 9 | 3 | 1 | 1 | 0 |
| 10 | 3 | 3 | 3 | 0 |
| 10 | 4 | 480 | 480 | 0 |
| 11 | 3 | 6 | 6 | 0 |
| 11 | 4 | 2,652 | 2,628 | 24 |
| 11 | 5 | 39,160 | 39,160 | 0 |

So 41,818 attachment templates suffice at eleven sites. The [wheel](https://github.com/eliottcassidy2000/math/blob/d93baa3de26d1fea47d809ace0421db2cd32c27a/research/riemann-dark-circle-anchor-first-reading-budget.md) gives the matching upper bound of twenty. The 24 figures count generated templates, not distinct isomorphism classes or every possible cut.

## Common physical grid

By [the two-row column-packing rule](https://github.com/eliottcassidy2000/math/blob/438a277a52ac64b7273540b621e6863d3d1f75ae/research/riemann-dark-circle-two-row-compression-sixteen-grid.md), mixed crossing components for at most eleven labels use at most floor((11+1)/3)=4 columns: pair components of type (1,1), and leave the other mixed types in separate columns. Remaining isolates need at most ceil(max shore size/2) columns after filling vacancies. For every surviving eleven-site template max shore size≤8, so four columns and 16 positions suffice. For the discarded cubic-edge cases a shore may consist of just two labels, so allow five columns and 20 positions for a bound covering *all* banks. Cuts at at most two vertices instead give an ambiguity directly by reflecting one side and, where needed, placing the two separator marks antipodally on this same even grid. Thus no irrational tuning is necessary; a 40-site alternating clock realizes the lower bound. This is a sufficient common grid size, not a proof that it is smallest.

## Standalone replay

```js
function cuts(n){
 const a=Array.from({length:1<<(n-1)},(_,i)=>2*i+1); // vertex 0 in first row
 const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
 return a.filter(x=>{const k=pop(x);return k>=2&&k<=n-2;}).sort((x,y)=>Math.min(pop(x),n-pop(x))-Math.min(pop(y),n-pop(y)));
}
function witness(n,E,rows){
 let p=new Int8Array(n),a=new Int8Array(n),b=new Int8Array(n);
 const root=x=>{while(p[x]!==x)x=p[x];return x};
 for(const mask of rows){let c=n;for(let i=0;i<n;i++)p[i]=i;
  for(const [u,v] of E)if(((mask>>u)^(mask>>v))&1){const U=root(u),V=root(v);if(U!==V){p[U]=V;c--;}}
  if(c===1)continue;a.fill(0);b.fill(0);let good=true;
  for(let i=0;i<n;i++)if(++((mask>>i)&1?a:b)[root(i)]>2){good=false;break;}
  if(good)return [mask,Array.from(p,(_,i)=>root(i))];
 }
 return null;
}
function run(n,h,m){
 const t=n-h,D=2*m-3*t-4*(h-1),H=[],rows=cuts(n);
 for(let i=0;i<h;i++)for(let j=i+1;j<h;j++)H.push([i,j]);
 const d=new Int8Array(h),E=[],opts=[];
 for(let k=1;k<=t;k++){
  let L=[];if(k===1){for(let i=0;i<h;i++)for(let j=i+1;j<h;j++)for(let l=j+1;l<h;l++)L.push([i,j,l]);}
  else {for(let i=0;i<h;i++)for(let j=0;j<h;j++)for(let l=j+1;l<h;l++)if(i!==j&&i!==l)L.push([i,j,l]);}
  opts[k]=L;
 }
 let checked=0,unhit=0,bestShore=0,first=null;const by={};
 function addH(j,take){if(take===0){
  for(const v of d)if(v<4)return;
  checked++;let w=witness(n,E,rows);
  if(!w){unhit++;first??=E.map(x=>x.slice());}
  else {let s=0;for(let x=w[0];x;x&=x-1)s++;s=Math.min(n-s,s);bestShore=Math.max(bestShore,s);by[s]=(by[s]??0)+1;}
  return;
 }
 if(H.length-j<take)return;
 const [u,v]=H[j];
 if(d[u]<D&&d[v]<D){d[u]++;d[v]++;E.push(H[j]);addH(j+1,take-1);E.pop();d[u]--;d[v]--;}
 addH(j+1,take);
 }
 function parts(left,maxk,K){if(!left){
  let target=m-2*t-K.length;if(target<0||target>H.length)return; 
  function place(i,j0,at){
   if(i===K.length){addH(0,target);return;}const k=K[i],L=opts[k];
   for(let j=j0;j<L.length;j++){
    const [c,l,r]=L[j];if(d[c]+k>D||d[l]===D||d[r]===D)continue;
    const old=E.length;d[c]+=k;d[l]++;d[r]++;
    for(let v=0;v<k;v++){E.push([c,at+v]);if(v+1<k)E.push([at+v,at+v+1]);}
    E.push([l,at],[r,at+k-1]);place(i+1,K[i+1]===k?j:0,at+k);
    E.length=old;d[c]-=k;d[l]--;d[r]--;
   }
  } place(0,0,h);return;}
 for(let k=Math.min(maxk,left,D);k>0;k--)parts(left-k,k,[...K,k]);
 }
 parts(t,t,[]);return {n,h,m,checked,unhit,bestShore,by,first};
}
const ans=[];for(const n of [9,10,11])for(let h=3;h<=n-6;h++){const a=run(n,h,2*n-3);console.log(a);ans.push(a);}
if(ans.some(x=>x.unhit)||ans.map(x=>x.checked).join()!=="1,3,480,6,2652,39160")throw Error("certificate");

```

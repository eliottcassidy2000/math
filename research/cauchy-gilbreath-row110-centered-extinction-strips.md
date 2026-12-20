# Certifying the row-110 Gilbreath seed with 36,619 coarse gap readings

On the first 262,144 consecutive prime half-gaps starting at 3 (ending at prime 3,681,151), keep all other exact magnitudes but replace **36,619** of the raw magnitudes by two-element sets of positive integers of the same parity, two apart. Every one of the 2^36619 independent completions has exactly the same row 110, with zero-based odd columns binary and the other columns at most 2. All preserve the leading wall before the seed and have a wholly binary row at 128. This is a finite, mixed-resolution certificate: the pair labels remain supplied data, and the certificate does not assert that the candidate pairs can be guessed from parity alone.

## Use the actual lifetime of a changed gap

Write A(r,i) for the reference difference triangle and q=2i+r for its centered coordinate. At row r+1 a cell's parents have centered coordinates q−1 and q+1. For one candidate change, run the exact difference rule only on children of sites where the altered and reference values differ. Use reference values at all unchanged parents. Once a row agrees everywhere, all later rows agree. Record the closed interval [L,R] of centered coordinates of **changed sites**, across all rows before agreement; it includes the changed raw site. Only occupied sites before extinction matter, not the whole depth-110 cone.

If such intervals for distinct gates have at least 3 between their closest endpoints, no gate can read two live parents from distinct changes in the same generation. Induction gives the combined actual value: at each site use the appropriate individual altered value if one exists, and the reference otherwise. This works for all subsets simultaneously and for multiple alternatives per site, by taking the enclosing interval over the alternatives. We restrict raw positions to j≥110 and j<N−110 here; the light cone of every such change misses the pre-seed left boundary. Then the original prime-2 leading wall follows by |1−2a|=1 when its half-gap neighbor a is 0 or 1. The exact common seed also carries through the rest of the finite replay. The observed seed in fact becomes binary at row 112; row 128 is the cap-and-lane deadline.

For interval [L,R], weighted interval scheduling takes the best earlier choice with right endpoint at most L−3. All alternatives at a single raw site share its time-zero address, so at most one alternative menu is selected there. The optimization is exact **within this separated centered-interval criterion**; there may be considerably larger feasible families with overlapping intervals or multi-gap sum observations. The published replay uses actual prime gaps to find the favorable menus. To check a supplied certificate without knowing which value occurred, choose a fixed reference member of each supplied menu (e.g. its minimum) and verify its single-site changes and disjoint strips. The same superposition proof applies. Indeed switching the reference inside each certified strip does not move changes outside it. The replay now checks each of the three banks again with all band coordinates filled by their lower values, rechecking each allowed replacement against that common reference and its original strip.

| Coarse observation restricted to selected position | Coarse positions | Of these with 3 choices | Latest single-edit extinction |
|---|---:|---:|---:|
| Two choices (maximize positions) | 36619 | 0 | 64 |
| Three choices (maximize positions) | 24629 | 24629 | 68 |
| Allow both, weight by number of alternatives | 31649 | 23083 | 64 |

The distinct integer counts in the menus are {x,y} with y=x±2 or {x−2,x,x+2}; hence no extra raw parity information is used at those sites beyond the menu itself. The first run saves 36,619 exact readings in this model; the three-choice-only run has 3^24629 completions. On fixed horizontal strips rather than strips centered in the light cone, the corresponding two-choice run saved 28,317 reads. This is a different model from [Lagrange's adjacent-pair sum certificate](https://github.com/eliottcassidy2000/math/blob/56fb18fde0a701dc6d085b785e6b362d55e904e6/research/lagrange-gilbreath-row110-paired-sum-erasure-certificate.md): sums are not interchangeable with individual buckets. Its conservative full-cone separation is exactly what we replaced by separation of actual live changes.

## Novelty ledger

- [Heraclitus's row-110 quotas](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) start with the cap and binary lane supplied. Here their full seed is recovered from exact readings elsewhere and independent coarse menus at the packed positions. [Across-fold seams](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/cross-fold-seams) and [local edits versus reads](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/local-update-global-read) motivate keeping the actual mark-lifetime instead of charging theoretical reach.
- [July tournament flip-rank](https://github.com/eliottcassidy2000/math/commit/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0) asks how many independent switches a fixed background can tolerate. The programmable subcube idea transfers; realizing all unlabeled tournaments does not.
- [July rational interval library](https://github.com/eliottcassidy2000/math/commit/7d72609ce69d3c5699fe3ace35a3d181a6db7535) separates clipping/translation from the quantity on each interval. Here centering the support before packing is the important change; the old lonely-runner length identities are not used.
- [June residual-set stratification](https://github.com/eliottcassidy2000/math/commit/45a95744630c6f30722be3d55c12ad071144e19b) charges only the configurations still surviving a comparison. Here we charge a changed site until it vanishes; the lonely-runner occupancy law itself does not transfer.
- [Euler's period-four seam](https://github.com/eliottcassidy2000/math/blob/f1aefb17d5c273ec9960bcd1c2b35014482ddc54/research/euler-gilbreath-period-four-dyadic-receipts.md) is another setting where an early exact extinction pays for all subsequent rows. The new computation does not assume periodic raw data. An all-prefix theorem would still need to guarantee sufficiently many gap changes die in appropriate strips, and nearby candidate pairs still require observation.

## Exact replay (JavaScript)


```js
function run(N=262144,D=110){
 const limit=4000000, is=new Uint8Array(limit+1), p=[];
 for(let i=3;i<=limit&&p.length<N+1;i+=2)if(!is[i]){p.push(i); for(let j=i*i;j<=limit;j+=2*i)is[j]=1;}
 if(p.length!==N+1)throw Error("short sieve");
 const A=[Uint16Array.from(p.slice(1),(x,i)=>(x-p[i])/2)];
 for(let r=1;r<=D;r++){const last=A[r-1], a=new Uint16Array(last.length-1);for(let i=0;i<a.length;i++)a[i]=Math.abs(last[i]-last[i+1]);A.push(a);}
 let lane=-1, wall=0; for(let e=0;e<2;e++)if(A[D].every((x,i)=>(i&1)!==e||x<=1))lane=e;
 for(let d=0;d<=D;d++)wall=Math.max(wall,A[d][0]);
 if(wall>1||lane<0||A[D].some(x=>x>2))throw Error([wall,lane]);
 const u=new Int32Array(D+2),v=new Int32Array(D+2);
 function die(j,y){
  let l=j,h=j,s=u,t=v,min=2*j,max=2*j;s[0]=y;
  for(let r=1;r<=D;r++){
   const a=A[r-1],b=A[r],L=Math.max(0,l-1),H=Math.min(b.length-1,h);
   let first=H+1,last=L-1;
   for(let i=L;i<=H;i++){
     const x=Math.abs((i>=l&&i<=h?s[i-l]:a[i])-(i+1>=l&&i+1<=h?s[i+1-l]:a[i+1]));
     t[i-L]=x;if(x!==b[i]){first=Math.min(first,i);last=i;}
   }
   if(first>last)return [r,min,max];
   min=Math.min(min,2*first+r);max=Math.max(max,2*last+r);
   if(first!==L)t.copyWithin(0,first-L,last-L+1);
   l=first;h=last;[s,t]=[t,s];
  }
  return [0,-1,-1];
 }
 const end=Array.from({length:2*N+D+4},()=>null);let alone=0, both=0;
 function add(j,x,ys,ds){const r=Math.max(...ds.map(d=>d[0])),l=Math.min(...ds.map(d=>d[1])),h=Math.max(...ds.map(d=>d[2]));const b=[j,x,ys,r,l,h];(end[h]??=[]).push(b);}
 for(let j=D;j<N-D;j++){
   const x=A[0][j], modes=(x>=3?[x-2,x+2]:[x+2]).map(y=>[y,die(j,y)]).filter(x=>x[1][0]);
   if(modes.length)alone++;if(modes.length>1)both++;
   for(const [y,d] of modes)add(j,x,[y],[d]);
   if(modes.length>1)add(j,x,modes.map(v=>v[0]),modes.map(v=>v[1]));
 }
 function solve(kind){
 const best=new Int32Array(end.length+1),back=[];const take=[];
 for(let h=0;h<end.length;h++){
    best[h+1]=best[h];if(!end[h])continue;
    for(const b of end[h]){
      const t=b[2].length;if(kind===1&&t!==1||kind===2&&t!==2)continue;
      const prev=Math.max(0,b[4]-2), z=best[prev]+(kind===3?t:1);
      if(z>best[h+1]){best[h+1]=z;back[h+1]=b;}
    }
 }
 for(let z=end.length;z>0;){if(best[z]===best[z-1]){z--;continue;}const b=back[z];take.push(b);z=Math.max(0,b[4]-2);}
 return take.reverse();}
 const pack=[solve(1),solve(2),solve(3)];const take=pack[0];
 function compare(take,which){
  let a=A[0].slice(); for(let j=0;j<take.length;j++){const [i,x,ys]=take[j];const mode=which(j);a[i]=mode<0?Math.min(x,...ys):ys[mode%ys.length];}
  for(let r=1;r<=D;r++){if(a[0]>1)throw Error("wall");let b=new Uint16Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);a=b;}
  if(a.some((v,i)=>v!==A[D][i]))throw Error("row");
 }
 for(const p of pack){compare(p,()=>0);compare(p,()=>-1);compare(p,j=>j%4-1);}
 let next=A[D];
 for(let r=D;r<128;r++){if(next[0]>1)throw Error("late wall");const b=new Uint16Array(next.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(next[i]-next[i+1]);next=b;}
 if(next.some(x=>x>1))throw Error("row 128 not binary");
 const genuine=A[0].slice(), seed=A[D].slice();
 for(const packOne of pack){
  A[0]=genuine.slice();
  const publicMenus=packOne.map(([j,x,ys,r,l,h])=>[j,[x,...ys].sort((a,b)=>a-b),l,h]);
  for(const [j,ys] of publicMenus) A[0][j]=ys[0];
  for(let r=1;r<=D;r++){const old=A[r-1], b=A[r]; for(let i=0;i<b.length;i++)b[i]=Math.abs(old[i]-old[i+1]);if(b[0]>1)throw Error("blind wall");}
  if(A[D].some((v,i)=>v!==seed[i]))throw Error("blind seed");
  let right=-Infinity;
  for(const [j,ys,l,h] of publicMenus){if(l-right<3)throw Error("strip gap");right=h;
   for(const y of ys.slice(1)){const [dead,L,R]=die(j,y);if(!dead||L<l||R>h)throw Error("blind local check");}}
 }
 return {N,D,last:p.at(-1),lane,wall,alone,both,counts:pack.map(k=>[k.length,k.filter(x=>x[2].length===2).length,Math.max(...k.map(x=>x[3]))]),sample:pack.map(p=>p.slice(0,5)),take:pack};
}
const r=run();
const want=[[36619,0,64],[24629,24629,68],[31649,23083,64]];
if(r.last!==3681151||r.lane!==1||JSON.stringify(r.counts)!==JSON.stringify(want))throw Error(JSON.stringify(r.counts));
console.log({last:r.last,lane:r.lane,counts:r.counts,alone:r.alone,both:r.both});
```

For a stricter observation menu, retain 1 and 2 exactly and use only the fixed four-wide bins beginning at 3, 7, 11, …, plus parity. The same centered-strip method certifies 29,700 independently coarsened sites, with last selected extinction at row 61. This comparison is not a new record for fixed bins.

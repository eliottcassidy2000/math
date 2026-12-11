# Residue hulls reduce the five-prime Schur frontier to 87 supports

This extends the [custom-denominator contrast](https://github.com/eliottcassidy2000/math/commit/68493e3c16934cc5b312dc8503cccbdf7579f7e2) and [four-prime classification](https://github.com/eliottcassidy2000/math/commit/95dae19cc69a33819c1782d9f6666fd75ab4a8b1). For every five-prime support with largest prime ≥67, the [general prime-stripping bound](https://github.com/eliottcassidy2000/math/commit/46e489afa1fd4349698a43180a595663713899f2) already removes that prime. Among the 8,568 five-prime supports with largest prime ≤61, the procedure below strips 8,481. For these supports the primary stable alias classification is the four-prime one: only the old dilated order-30 doublets when 30 divides the circumference. The 87 other supports are **uncertified**, not shown to alias.

## Keep the occupied denominator slots and their individual widths

Let B be the product of the four retained primes and R the prime to strip. Choose an integer denominator d. A retained prime p contributes step 1/p if p divides d, and b/p=(a+1/p)/d otherwise, where db≡1 mod p and a=(db−1)/p. Thus each subset of steps has an integer slot j modulo d and a positive residual displacement. Instead of surrounding every slot by the same worst-case interval, keep its actual minimum and maximum residual over reachable subsets. For each new step, union the old extrema with the shifted extrema and take min/max by slot. This requires only O(d) states and O(d × number of directions) updates. All endpoint arithmetic is integral in units 1/(dB). The hulls are actual enclosing arcs, with overlaps merged on the circle; empty slots create larger gaps automatically.

For a nonzero mixed R-chart, some translate of the chosen tensor contrast has nonzero reading, so every chart row pays for a site in its corresponding corner list. Enlarge to the new union of residue hulls to lower this charge. For a gap of length g in the hull union, the exact minimum of the sum over a translated R-grid of its distance tent is

    Rg²/4 − dist(Rg/2,Z)²/R.

Indeed a phase minimum occurs with an endpoint of the gap on the grid (those endpoints give all upward slope jumps); summing from the endpoint gives the formula. Summing individual minima is valid even when the optimal phases for different gaps disagree. A total >1 excludes the mixed chart under the normalized Fermi budget. A pure chart strips the largest prime into the stronger divisor frame, so the original two signed moments and the entire rescaling survive.

## Exact five-prime replay

For d=1,…,24, applying the same per-gap minimum to the uniform enclosing arcs strips **8,425** supports. Using the residue hulls instead strips **8,460** (35 more), for example B=2·3·5·7, R=41 with d=14. These are counts for the stated denominator bank, not an assertion that every possible uniform-envelope choice fails on those 35.

On the remaining 108 supports, enumerate all actual nonzero tensor steps up to negating each step, which only translates the corner list. Compute the exact global phase minimum: distance to the points is piecewise linear; only the corners give upward slope jumps. Hence evaluate precisely the phases where any corner is sampled. This strips **21 more**, giving **8,481**. The last 87 have largest prime distribution 11:1, 13:5, 17:13, 19:23, 23:23, 29:10, 31:9, 37:3. They are the remaining inputs for signed mixed-chart certification, not positive counterexamples.

```js
 function gaps(P,d,rough=false){
  let B=P.reduce((a,b)=>a*b,1);
  let lo=Array(d).fill(Infinity),hi=Array(d).fill(-Infinity);lo[0]=hi[0]=0;
  for(const p of P){
   let a,b;
   if(d%p===0){a=d/p;b=0;}
   else{let e=1;while(d*e%p!==1)e++;a=(d*e-1)/p;b=B/p;}
   const l=lo.slice(),h=hi.slice();
   for(let j=0;j<d;j++)if(lo[j]!==Infinity){
    const k=(j+a)%d;l[k]=Math.min(l[k],lo[j]+b);h[k]=Math.max(h[k],hi[j]+b);
   }
   lo=l;hi=h;
  }
  const M=B*d,I=[];
  for(let j=0;j<d;j++)if(rough||lo[j]!==Infinity){
    const len=rough?P.filter(p=>d%p!==0).reduce((a,p)=>a+B/p,0):hi[j]-lo[j];
    const left=rough?j*B:(j*B+lo[j])%M,right=left+len;
    if(len>=M)return [M,[]];
    if(right>M)I.push([left,M],[0,right-M]); else I.push([left,right]);
  }
  I.sort((a,b)=>a[0]-b[0]);const J=[];
  for(const [a,b] of I){if(J.length&&a<=J.at(-1)[1])J.at(-1)[1]=Math.max(b,J.at(-1)[1]);else J.push([a,b]);}
  const G=J.map(([a,b],i)=>(i+1<J.length?J[i+1][0]:J[0][0]+M)-b);
  return [M,G.filter(Boolean)];
 }

 function bound([M,G],R){
  const q=BigInt(R),v=BigInt(M),D=4n*q*v*v;
  let N=0n;
  for(const g of G){const t=q*BigInt(g),a=t%(2n*v),b=a>v?2n*v-a:a;N+=t*t-b*b;}
  return [N,D];
 }
 const ps=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61];
 let stats=[0,0,0,0], s47=[0,0,0,0],example=[],pending=[];
 for(let i=0;i<ps.length;i++)for(let j=i+1;j<ps.length;j++)for(let k=j+1;k<ps.length;k++)for(let l=k+1;l<ps.length;l++)for(let m=l+1;m<ps.length;m++){
  const P=[ps[i],ps[j],ps[k],ps[l]], R=ps[m];
  let old=false, pass=false, first=null;
  for(let d=1;d<=24;d++){
   const [a,b]=bound(gaps(P,d),R),[c,e]=bound(gaps(P,d,true),R);
   if(a>b){pass=true;if(!first)first=[d,a.toString(),b.toString()];}
   if(c>e)old=true;
  }
  if(!pass)pending.push([P,R]);
  if(old&&!pass)throw Error("nesting");
  const count=A=>{A[0]++;A[1]+=+old;A[2]+=+pass;A[3]+=+(pass&&!old);};
  count(stats);if(R<=47)count(s47);
  if(pass&&!old&&example.length<6)example.push([P,R,first]);
 }
 console.log({stats,s47,example});

const corner=function(P,R){
 const B=P.reduce((x,y)=>x*y,1), q=BigInt(R), v=BigInt(B);
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
 const total=q*v;
 let proof=null;
 function inspect(C,steps){
  C=C.slice().sort((a,b)=>a-b);
  const gaps=C.map((a,i)=>(i+1<C.length?C[i+1]:C[0]+B)-a);
  let n=0n;for(const g of gaps){const t=q*BigInt(g),a=t%(2n*v),b=a>v?2n*v-a:a;n+=t*t-b*b;}
  if(n>4n*q*v*v){proof=steps.slice();return;}
  let min=Infinity;
  for(const h of new Set(C.map(x=>x*R%B))){
   let cost=0,j=0;
   for(let k=0;k<R;k++){
     const x=h+k*B;
     while(j<C.length&&C[j]*R<x)j++;
     const l=j>0?C[j-1]*R:(C.at(-1)-B)*R;
     const r=j<C.length?C[j]*R:(C[0]+B)*R;
     cost+=Math.min(x-l,r-x);
   }
   min=Math.min(min,cost);
   if(min<=Number(total))return;
  }
  proof=steps.slice();
 }
 function gen(i,C,S){
   if(i===P.length){inspect(C,S);return;}
   const p=P[i];for(let k=1;k<=Math.floor(p/2)&&!proof;k++){
    const s=k*B/p;
    gen(i+1,[...C,...C.map(x=>(x+s)%B)],[...S,k]);
   }
 }
 gen(0,[0],[]);
 return proof;
};
const rest=[];
for(const [P,R] of pending)if(!corner(P,R))rest.push([P,R]);
if(JSON.stringify(stats)!=="[8568,8425,8460,35]"||rest.length!==87)throw Error("census");
console.log(rest);
```

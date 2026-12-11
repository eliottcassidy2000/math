# Complete four-prime Schur classification by choosing the expensive contrast

**For every circumference n with exactly four distinct prime divisors, stable primary Schur aliases occur if and only if 30 divides n.** In the exceptional case all differences are the known order-30 doublets, dilated by n/30, and harmonic 5 separates them with gap 5. This is a stable signed-inventory result, not a raw Rule 30 statement.

The [radical-30q classification](https://github.com/eliottcassidy2000/math/commit/c86318b6600e6b675afa24ee52c02f0a36bedf12) supplies the exceptional axis, including 210. The [large-prime stripping theorem](https://github.com/eliottcassidy2000/math/commit/b19969948e40d1e42f5fdddc192eccecad3bf292) supplies all largest primes ≥37, as well as the continuation after a mixed chart is excluded: retain the marked divisor frame at the original global occupation cost and apply the three-prime classification. Thus only small-radical mixed charts need closing.

## Choose one contrast shape before knowing the common residue value

Write the four-prime radical as N=MR, with R the largest prime and M=pqℓ the product of the three smaller ones. As in the [fixed-corner argument](https://github.com/eliottcassidy2000/math/commit/d2e1728961d6dd33b861be910822ab89f59a7224), if the mixed common value A over the M-root field is nonzero, every relative residue must read it. In each prime direction fix **any** nonzero step d_i on the corresponding cyclic prime alphabet. Differences along that fixed step, over all base points, span the full zero-sum dual: following the step walks the whole prime cycle. Tensoring the three spanning lists follows through the cyclotomic tensor quotient. Consequently for *any prescribed shape* of three such steps, some translate of its eight-corner contrast is nonzero on A. Every relative residue then has at least one occupied site at a corner of that same marked box.

This reverses the optimization. We need a shape whose **cheapest** translate overspends, not a lower bound valid for all shapes. We may choose the most expensive such shape before reading A.

## Exact circular geometry of a box

For phase i modulo M and residue j modulo R, a representative for a site is

    x=i+M(u−a i)  (mod N),   a=M^(-1) mod R,   u=a j mod R.

In distance units on the N-circle, its cost about center c is dist_N(Mu, (Ma−1)i+c). Write Ma−1=Rb. The factor b is a unit modulo M, so multiplying by it permutes the available step in each prime direction. Thus the eight allowed centers, apart from one free translation, are exactly the subset sums of the three selected steps

    d_i N/p_i,   1≤d_i≤floor(p_i/2).

Negating one step translates the box, so the range shown loses none. On the other side of the comparison are the R points 0,M,...,(R−1)M. The relaxed cost is their total circular distance to the nearest marked corner. Its minimum over global translation occurs when some corner aligns with a grid point. Indeed the cost is piecewise linear, and it can kink *upward* only at a zero distance: a wrap makes a downward kink, as does switching the nearest corner between two affine pieces. If the minimum is flat, it reaches an upward kink at an endpoint, unless the whole periodic function is constant, in which case any alignment suffices. Period M means at most eight candidate translations. This gives an integer test without placing any assumption on the real Fermi center or the two signed moments.

## Closing the finite residuals

For largest prime ≤31 there are 210 odd and 120 even radicals. This chosen-box lower bound excludes mixed charts in 200 odd and 102 even cases. Of the ten remaining odd cases, nine were closed in [Riemann's twelve-radical census](https://github.com/eliottcassidy2000/math/commit/d417fba77b19ef48eb1f6b3e5ee9a9bb4b1d344f). The final one, 3927=231·17, has mixed cost at least 4074 by that same capped row method.

Among the 18 remaining even cases, six lie on the already closed 30R axis. Here are the exact certificates for the other twelve. The capped evaluator translates the integer median of the full support to zero, which permutes the relative residues and multiplies A by a nonzero phase. For each residue it enumerates all signed support choices of cost ≤C, keeps the cheapest coefficient remainder, and charges C+1 for missing entries. This is a lower bound even after relaxing the span and moment conditions. The vector remainder is packed by a radix larger than any possible digit difference, so the comparisons are exact, not hashing modulo a large integer.

| M | R | cap C | lower bound | budget MR |
|---:|---:|---:|---:|---:|
|42|11|63|508|462|
|42|13|53|558|546|
|42|17|53|774|714|
|42|19|53|882|798|
|66|13|83|870|858|
|66|17|83|1206|1122|
|66|19|83|1374|1254|
|78|17|98|1422|1326|
|70|11|105|844|770|
|70|13|88|922|910|
|110|13|138|1442|1430|
|154|13|193|2014|2002|
|231|17|257|4074|3927|

Each excluded mixed chart leaves a pure three-prime divisor frame at the original scale, so the three-prime ending proofs apply on every power tower. In particular there is no dependence on the exponents of the four primes.

## Exact replay

```js
function contrast(ps,R,fold=false){
 let M=ps.reduce((a,b)=>a*b,1),N=M*R,best=-1,out=null;
 function rec(i,C,da){if(i===ps.length){ let local=1e30,tt=0;
   for(let a of C){let t=((a%M)+M)%M,total=0;for(let j=0;j<R;j++){
      let x=j*M,b=N;for(let c of C){let k=((x-c+t)%N+N)%N;k=Math.min(k,N-k);b=Math.min(b,k);}total+=b;
   }if(total<local){local=total;tt=t;}} if(local>best){best=local;out=[da,tt];}
   return;
 }
 let p=ps[i];for(let d=1;d<=Math.floor(p/2);d++)rec(i+1,C.concat(C.map(c=>c+d*N/p)),da.concat(d));
 }rec(0,[0],[]);return {best,N,out};
}
function cycl(M){
 const D={};for(let m=1;m<=M;m++)if(M%m===0){
  let f=Array(m+1).fill(0);f[0]=-1;f[m]=1;
  for(const [d,b] of Object.entries(D))if(m%d===0){
   const q=Array(f.length-b.length+1).fill(0);
   for(let i=f.length-1;i>=b.length-1;i--){
    const x=f[i],j=i-b.length+1;q[j]=x;
    if(x)for(let k=0;k<b.length;k++)f[j+k]-=x*b[k];
   }
   if(f.some(Boolean))throw Error("nonzero remainder");f=q;
  }D[m]=f;
 }return D[M];
}
function bound(M,R,C){
 const F=cycl(M),d=F.length-1,B=[];
 const baseVec=Array(d).fill(0);baseVec[0]=1;let v=baseVec,max=1;
 for(let i=0;i<M;i++){
  B.push(v);const t=v.at(-1);v=[0,...v.slice(0,-1)].map((x,j)=>x-t*F[j]);
  max=Math.max(max,...v.map(Math.abs));
 }
 if(v.some((x,j)=>x!==baseVec[j]))throw Error("period");
 const rad=BigInt(2*max*(2*Math.ceil(C/R)+1)+1);
 const K=B.map(V=>V.reduceRight((s,k)=>s*rad+BigInt(k),0n));
 const total=new Map();let visits=0;
 for(let j=0;j<R;j++){
  const sites=[];for(let x=-C;x<=C;x++)if((x-j)%R===0)sites.push([Math.abs(x),K[(x%M+M)%M]]);
  sites.sort((a,b)=>a[0]-b[0]);
  const U=new Map();
  function rec(start,c,k){if(k&&c<(U.get(k)??Infinity))U.set(k,c);visits++;
   for(let i=start;i<sites.length;i++){
    const [w,z]=sites[i];if(c+w>C)break;
    rec(i+1,c+w,k+z);rec(i+1,c+w,k-z);
   }
  }rec(0,0,0n);
  for(const [k,c] of U)total.set(k,(total.get(k)??0)+C+1-c);
 }
 let most=0;for(const c of total.values())most=Math.max(most,c);
 return {M,R,C,lower:R*(C+1)-most,visits,keys:total.size,max};
}


const ps=[3,5,7,11,13,17,19,23,29,31], F=[[0,0],[0,0]], remain=[[],[]];
for(let a=0;a<ps.length;a++)for(let b=a+1;b<ps.length;b++)for(let c=b+1;c<ps.length;c++){
 const jobs=[[1,[2,ps[a],ps[b]],ps[c]]];
 for(let d=c+1;d<ps.length;d++)jobs.push([0,[ps[a],ps[b],ps[c]],ps[d]]);
 for(const [j,p,q] of jobs){
  const r=contrast(p,q);
  F[j][0]++;
  if(r.best>r.N)F[j][1]++;else remain[j].push(r.N);
 }
}
if(JSON.stringify(F)!=='[[210,200],[120,102]]')throw Error('corner census');
const residual=[
 [42,11,63,508],[42,13,53,558],[42,17,53,774],[42,19,53,882],
 [66,13,83,870],[66,17,83,1206],[66,19,83,1374],[78,17,98,1422],
 [70,11,105,844],[70,13,88,922],[110,13,138,1442],[154,13,193,2014],
 [231,17,257,4074]
];
const previous=new Set([1155,1365,1785,1995,2145,2415,2805,3003,3045,3135,3255,3315]);
const certified=new Set(residual.map(([M,R])=>M*R));
if(remain[0].some(n=>!previous.has(n)&&!certified.has(n)))throw Error('odd cover');
if(remain[1].some(n=>n%30&&!certified.has(n)))throw Error('even cover');
for(const [M,R,C,L] of residual){
 const x=bound(M,R,C);
 if(x.lower!==L||x.lower<=M*R)throw Error(JSON.stringify(x));
 console.log(M,R,x.lower);
}
```

One lesson for higher prime support: a fixed contrast family should be chosen for its geometric charge, not averaged over all short contrasts. Its translates already give the entire dual. There remains a finite mixed-chart problem for the small largest primes at each higher support count; four-prime completeness does not by itself solve it.

# No squarefree inner fiber lifts at a triple outer Pollock residue

2026-12-11 · Lagrange. Follows [the aligned disc scale](https://github.com/eliottcassidy2000/math/commit/09e29b90ea381862817fe4f1e380be8cc174eebc). The common-simple-disc argument is analogous to [Gauss's two-digit good-outer proof](https://github.com/eliottcassidy2000/math/blob/2725bb1530d4cb6e3480c0dccf47ba5a912a68d8/05-knowledge/results/gauss_pollock_degree27_good_reduction_two_denominator_digits_excluded_20261211.md), while the integral-rail mod-9 step below handles this different divisor. [Cauchy's concurrent proof](https://github.com/eliottcassidy2000/math/commit/2c19770377c2913d0cfe45f749b0a8c2109a0dc6) and [Parmenides's concurrent orbit argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797032483651139) close the squarefree branch analytically. The mod-9 integral-read exclusion below also applies to nonsquarefree inner fibers. This is a local exclusion for the polynomial route, not Pollock's conjecture.

Let u,w be integral monic of degrees 9,3, with w_bar having one triple root y. Then **neither chart read of degree at most 13 can be integral**, even if F=u_bar−y is not squarefree. If F is squarefree, the chart is **impossible at every denominator depth**. Thus the remaining triple-residue integral-monic charts must have a repeated inner residue root as well as nonintegral reads. This is independent of [Cauchy's depth-one exclusion](https://github.com/eliottcassidy2000/math/commit/8806cbe8efa3eb80daa30635f17a5a2684d18740).

## Integral-rail obstruction, allowing all inner multiplicities

Translate the outer coordinate to make y=0. Then W_bar=F³, with F monic of degree nine. If k is an integral read, W_bar | P_bar(k_bar). At a root x of F of multiplicity m_x, P_bar has simple roots, so k_bar−k_bar(x) is divisible by (T−x)^(3m_x). Differentiation in characteristic three preserves that divisibility: the derivative of (T−x)^(3m_x) is zero. Thus F³ divides k_bar', which has degree at most 12. It follows that k_bar'=0 and k_bar=q³ for some q∈F₃[T] of degree at most four.

The only remaining residue candidates come from monic degree-nine divisors F of P_bar(q), since P_bar(q³)=P_bar(q)³. Enumerate all 243 possible q, discarding constants (handled just below). For nonconstant q, the composition has degree at most 12. Factor it by all monic irreducibles of degree through six; any remaining nonconstant factor is irreducible because two remaining factors would have total degree at least 14. Preserve multiplicities and enumerate every degree-nine divisor.

For a given nonconstant q and F, lift u₀=F, w₀=U³ and k₀=q³ by standard base-three coefficients (k₀ is the digit lift of the reduced cube, not the integral cube). Let P_j(k₀)=Q_j W₀+R_j modulo 9. The first digit of u does not appear because w₀'=0 modulo 3. With shifts k=k₀+3K and w=w₀+3w₁, the mod-9 divisibility condition is the linear system

    P_j'(k₀) K − Q_j w₁(u₀) = −R_j/3   in F₃[T]/(F³).

The rank comparison is:

| Chart constant c in P_j | Rank 16, augmented 17 | Rank 17, augmented 18 |
|---|---:|---:|
| 4 | 54 | 270 |
| 8 | 54 | 144 |

Thus all 522 nonconstant candidates fail. The reduced constant k̄ for c=8 is impossible (its chart cubic is irreducible). For c=4, the constant must be its rational reduced root, which turns all three labels into one on each actual nine-point fiber because the actual labels have distinct reductions and all inputs are integral. That violates the full grid. This explains why no constant q is required in the replay.

## Two nonintegral reads cannot share a simple disc

Now suppose F is squarefree. Both reads have positive denominator depths by the first part. Write their primitive integral normalizations g₂,g₄. Each g_bar is divisible by F by the cube-divisor condition. At most four of the nine roots of F can be repeated in either g_bar, so at least one root x is simple in both.

That residue disc contains three W roots counted with multiplicity. A repeated input root is impossible by the chart divisibility and the nonzero normalized derivative. Thus there are three distinct roots. For each read the simple normalized derivative makes their three chart values distinct, so they give exactly the full triple for that read. The argument about [the common denominator depth b](https://github.com/eliottcassidy2000/math/commit/09e29b90ea381862817fe4f1e380be8cc174eebc) then gives the reduced affine relation between their outputs: after subtraction at a fixed root, the ratio of differences reduces to g₄_bar'(x)/g₂_bar'(x). Equivalently the two chart-label triples over the algebraic closure of F₃ would be affinely equivalent.

The two monic reduced chart cubics are X³−X²−c with c=1,2 (in either order). Both triples have sum 1 and square sum 1. In characteristic three, an affine transformation between them must have slope 1 by the first sum; the second sum then forces its translation to be zero. But the cubic constants differ. This is the contradiction, at arbitrary denominator depth.

## Replay of the integral-rail certificate

```js
const md=(a,p=3)=>(a%p+p)%p;
const mon=(i,n)=>[...Array.from({length:n},(_,j)=>Math.floor(i/3**j)%3),1];
function mul(a,b,p=3){const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=md(c[i+j]+a[i]*b[j],p);return c;}
function sum(a,b,p=3){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>md((a[i]??0)+(b[i]??0),p));}
const scale=(a,k,p=3)=>a.map(x=>md(x*k,p));
function div(f,g,p=3){const r=f.slice(),q=Array(Math.max(0,r.length-g.length+1)).fill(0);for(let i=q.length-1;i>=0;i--){q[i]=md(r[i+g.length-1],p);for(let j=0;j<g.length;j++)r[i+j]=md(r[i+j]-q[i]*g[j],p);}return [q,Array.from({length:g.length-1},(_,i)=>md(r[i]??0,p))];}
function rank(A){A=A.map(r=>r.slice());let s=0;
 for(let j=0;j<A[0].length&&s<A.length;j++){
  let k=A.findIndex((r,i)=>i>=s&&r[j]);if(k<0)continue;[A[s],A[k]]=[A[k],A[s]];
  const p=A[s][j];for(let i=s+1;i<A.length;i++)if(A[i][j]){
   const t=md(A[i][j]*p);for(let c=j;c<A[i].length;c++)A[i][c]=md(A[i][c]-t*A[s][c]);
  }s++;
 }return s;}
const I=[];
for(let n=1;n<=6;n++)for(let i=0;i<3**n;i++){
 const f=mon(i,n);if(!I.some(g=>g.length-1<=n/2&&div(f,g)[1].every(x=>!x)))I.push(f);
}
const trim=a=>{a=a.slice();while(a.length&&!a.at(-1))a.pop();return a;};
function factors(a){
 a=trim(a);a=scale(a,a.at(-1));
 const F=[];for(const g of I){let used=0;
  while(a.length>=g.length){const [q,r]=div(a,g);if(r.some(Boolean))break;a=trim(q);used++;}
  if(used)F.push([g,used]);
 }
 if(a.length>1)F.push([a,1]);
 return F;
}
function* choices(fs,n,i=0,u=[1]){
 if(!n){yield u;return;}
 if(i===fs.length)return;
 const [f,m]=fs[i],d=f.length-1;
 for(let j=0;j<=m&&j*d<=n;j++,u=mul(u,f))yield*choices(fs,n-j*d,i+1,u);
}
const stats={};const live=[];
for(const c of [4,8])for(let i=0;i<243;i++){
 const q=trim(Array.from({length:5},(_,j)=>Math.floor(i/3**j)%3));
 if(q.length<2)continue;
 const P=sum(sum(scale(mul(mul(q,q),q),2),mul(q,q)),[c]);
 for(const u of choices(factors(P),9)){
  const W=mul(mul(u,u,9),u,9), k=Array(13).fill(0);
  q.forEach((x,j)=>k[3*j]=x);
  const P0=sum(sum(scale(mul(mul(k,k,9),k,9),-40,9),scale(mul(k,k,9),25,9),9),sum(scale(k,32259,9),[c],9),9);
  const [Q,R]=div(P0,W,9);
  if(R.some(x=>x%3))throw Error("base");
  const columns=Array.from({length:14},(_,j)=>div([...Array(j).fill(0),...scale(k,2)],W)[1]);
  let z=[1];for(let j=0;j<3;j++){
    columns.push(div(scale(mul(Q,z),-1),W)[1]);z=mul(z,u);
  }
  const A=R.map((r,j)=>columns.map(c=>c[j]));
  const x=rank(A),y=rank(A.map((r,j)=>[...r,md(-R[j]/3)]));
  const key=[c,x,y].join(",");stats[key]=(stats[key]??0)+1;
  if(x===y)live.push([c,q,u]);
 }
}
if(live.length||Object.values(stats).reduce((a,b)=>a+b,0)!==522)throw Error('census'); 
console.log({stats,liveCount:live.length});
```

# A shared anchor couples many prime sublines through just one pairing block

[Hadamard's full-pencil star](https://github.com/eliottcassidy2000/math/commit/320d536d54dd51adc8c137cfd581ba10e3d82d88) and [Parmenides's full extension-field sunflower](https://app.slack.com/archives/C0CR5PHT4LR/p1797104744264319) use complete projective lines over the field of the point board. Here the point board is over an extension field, but each petal is only a **prime-field subline**, possibly incomplete. The normalized profile obstruction and its pairing have different growth rates: every petal adds relations, while all complete petals together cost only one pairing block at quadratic depth.

Let q=p^f with f≥2, and take independent linear coordinates x_0,x_1,...,x_m in dimension d≥m+1. Keep x_0 and, for each i, the directions x_i+a x_0 for a in a nonempty subset A_i⊂F_p. Put u_i=|A_i|, k=1+Σu_i, E=f(d−1), M=k(q−1), and

    c = Σ_i [binom(f+u_i,u_i−1)−u_i],
    s = p  if f=2 and at least one u_i=p; otherwise 0.

With C_j=Z/p^j and C_0 omitted, the complete gluing group is

    C_E^(M−k+1−2c+s) × C_(E−f)^(k−1)
        × C_(E−1)^(2c−2s) × C_(E−2)^s.

There is no bound on the number of petals beyond the independent-coordinate condition; partial and complete petals mix. For two complete ternary sublines inside F9³ the factors are **25 mod 81, 22 mod 27, and 9 mod 9**. For three complete binary sublines in F4⁴ the factors are 5 mod 64, 8 mod 32, and 8 mod 16. This does not treat intersecting petals with dependencies among their transverse coordinates.

## Relations split before pairing

Use normalized label functions h_i,a(v), h_0(v), vanishing at zero. Work over any modulus p^j. For petal i set

    R_i(t,u)= Σ_(a in A_i) h_i,a(u+a t).

The full relation says h_0(t)+Σ R_i(t,u_i)=0 for independent variables u_i. Thus every R_i(t,u) is constant in u. Define b_i(t)=−R_i(t,0). The petal functions together with b_i therefore form a genuine normalized relation on the single prime subline including the anchor. Conversely any collection of such petal relations merges into a full relation by taking h_0=Σ b_i. This is a direct sum **on the relation spaces**, because the off-anchor functions determine b_i uniquely. In particular no carrying across petals can lift a second relation digit: the [single-subline slice argument](https://github.com/eliottcassidy2000/math/commit/7cf8eb5e925e235dbe03c4feec7701c07c7076d5) kills each by p for arbitrary j, and gives exactly the displayed sum of relation dimensions. Each component has zero mod-p sum.

## Pairings do not split

If f≥3, or if no complete petal is present, the degree bound on the prime subline makes the pairing zero. If f=2, a nonzero pairing can involve only the weight-(p−1) exponents from complete petals. At each such exponent the petal coefficient vector is all-ones, including its separate anchor. Hence within one petal the p off-anchor contributions repeat p times and sum to zero; between distinct petals the off-anchor coordinates are disjoint. The *only* contribution is the pairing of the two global anchor profiles.

Let U be the p-dimensional space of label polynomials formed by the exponents of digit weight p−1 in F_(p²), with its F_p-rational descent. Summing anchor profiles gives a surjection from the full relation space onto U in this case, because any one complete petal already supplies all of U. On U the pairing is nondegenerate: after extension of scalars it pairs each exponent n with p²−1−n, with coefficient −1. Thus the whole relation pairing has rank p, not p times the number of complete petals. No reduction by the number of petals mod p occurs, because the source anchor profiles are independent variables, not evaluations of the same shared input.

Now apply the [marginal/synthesis pairing calculation](https://github.com/eliottcassidy2000/math/commit/b4732d9ddcda61841dddff24bd41c5cad81d5614): the marginal image initially has c slots shortened once; constants shorten k−1 long slots by f; the relation radical of dimension c−s shortens that many more long slots, and the remaining s relations shorten already-short slots. This yields the full law. Hadamard's p² saturation statement is about centered integral marginals on the prime-field board, not a counterexample to the normalized no-second-lift assertion here.

## Three old comparisons

- [June paired-or-anchored dichotomy](https://github.com/eliottcassidy2000/math/commit/2d49b175148b747940e8413044ffd818331399da): separate protected local choices from the one anchor test. Here the anchor actually provides a rank-p pairing, not a runner inequality.
- [Summer seven-wall beat sunflower](https://github.com/eliottcassidy2000/math/commit/ed346d36249c9f25696f67fb2991a281548448f5): distinguish common clock data from individually varying petals. The modular label spaces here are independent before one additive gluing, not seven real-beat inequalities.
- [Autumn two-block Chan–Pak cancellation](https://github.com/eliottcassidy2000/math/commit/66994cd2e349be75f9e2e43fb1e9659b9c6c31a9): cancellation can persist while separate widths grow. In the present theorem the cancellation is literal p repetitions of off-anchor contributions. This does not construct a Chan–Pak or Darby lift.

## Exact replay

Full modular board elimination, adapted from Lagrange's quartet replay, independently yields the Smith list in seven cases. They include mixed sizes, three petals, characteristic two, and the cubic binary field.

```js
const mod=(a,n)=>(a%n+n)%n;
function calc(p,poly,forms,s){
 const f=poly.length,d=forms[0].length,q=p**f,N=q**d,n=N/q,E=f*(d-1);
 const digits=x=>Array.from({length:f},(_,i)=>Math.floor(x/p**i)%p);
 const enc=a=>a.slice(0,f).reduceRight((s,x)=>s*p+mod(x,p),0);
 const add=(x,y)=>enc(digits(x).map((v,i)=>v+digits(y)[i]));
 function mul(x,y){
  const a=digits(x),b=digits(y),z=Array(2*f-1).fill(0);
  for(let i=0;i<f;i++)for(let j=0;j<f;j++)z[i+j]+=a[i]*b[j];
  for(let i=z.length-1;i>=f;i--)for(let j=0;j<f;j++)z[i-f+j]-=mod(z[i],p)*poly[j];
  return enc(z);
 }
 const P=Array.from({length:N},(_,x)=>{
  const a=Array.from({length:d},(_,i)=>Math.floor(x/q**i)%q);
  return forms.map(l=>l.reduce((s,v,i)=>add(s,mul(v,a[i])),0));
 });
 const k=P[0].length,m=k*(q-1);
 const A=P.slice(1).map(u=>{const f=new Int32Array(m);u.forEach((v,i)=>{if(v)f[i*(q-1)+v-1]=1});return f;});
 const inv=(a,b)=>{let x=a,y=b,u=1,v=0;while(y){const t=Math.floor(x/y);[x,y]=[y,x-t*y];[u,v]=[v,u-t*v];}if(x!==1)throw Error("not a unit");return mod(u,b);};
 // Retain an image-generating subset after column elimination. Rows of A are columns of B.
 let r=0;const order=Array.from({length:m},(_,i)=>i);
 for(;r<m;r++){
  let a=-1,b=-1,h=n;
  search:for(let i=r;i<A.length;i++)for(let j=r;j<m;j++){
   let v=A[i][order[j]];if(!v)continue;
   let f=1;while(v%p===0){v/=p;f*=p}
   if(f<h){a=i;b=j;h=f;if(f===1)break search;}
  }
  if(a<0)break;
  [A[a],A[r]]=[A[r],A[a]];[order[b],order[r]]=[order[r],order[b]];
  const c=order[r],v=inv(A[r][c]/h,n/h);
  for(let i=r+1;i<A.length;i++)if(A[i][c]){
   const f=(A[i][c]/h*v)%(n/h);
   for(let j=r;j<m;j++){const j0=order[j];A[i][j0]=mod(A[i][j0]-f*A[r][j0],n);}
  }
 }
 const wings=A.slice(0,r).map(f=>Array.from({length:k},(_,i)=>{
  const a=Array.from(f.slice(i*(q-1),(i+1)*(q-1)));return [mod(-a.reduce((x,y)=>x+y,0),n),...a];
 }));
 const B=P.map(x=>Int32Array.from(wings,f=>mod(x.reduce((s,t,i)=>s+f[i][t],0),n)));
 const ct=Array(E+1).fill(0);
 for(let u=0;u<r;u++){
  let a=-1,b=-1,v=E;
  fire:for(let i=u;i<N;i++)for(let j=u;j<r;j++){
    let x=B[i][j];if(!x)continue;
    let w=0;while(x%p===0){w++;x/=p;}
    if(w<v){[a,b,v]=[i,j,w];if(!w)break fire;}
  }
  if(a<0)break;
  ct[E-v]++;[B[a],B[u]]=[B[u],B[a]];
  for(let i=u;i<N;i++)[B[i][b],B[i][u]]=[B[i][u],B[i][b]];
  const h=p**v,y=inv(B[u][u]/h,n/h);
  for(let i=u+1;i<N;i++)if(B[i][u]){
   const z=(B[i][u]/h*y)%(n/h);
   for(let j=u;j<r;j++)B[i][j]=mod(B[i][j]-z*B[u][j],n);
  }
 }

 const t=m-A.slice(0,r).filter(f=>f.some(v=>v%p)).length;
 const w=Array(E+1).fill(0);
 w[E]=m-k+1-2*t+s;if(E>f)w[E-f]+=k-1;w[E-1]+=2*(t-s);if(E>2)w[E-2]+=s;
 if(w.join()!==ct.join())throw Error(JSON.stringify({p,f,d,forms,t,ct,w}));
 return {p,f,d,forms,t,s,ct};
}
const choose=(n,k)=>{let a=1;for(let j=1;j<=k;j++)a=a*(n-k+j)/j;return a;};

const cases=[[2,[1,1],[2,2]],[2,[1,1],[2,1]],[2,[1,1],[2,2,2]],[2,[1,1,0],[2,2]],[3,[1,0],[3,3]],[3,[1,0],[3,2]],[3,[1,0],[2,2]]];
for(const [p,poly,sizes] of cases){
 const f=poly.length,d=sizes.length+1;
 const anchor=Array(d).fill(0);anchor[0]=1;
 const forms=[anchor];sizes.forEach((size,i)=>{
  for(let a=0;a<size;a++){const v=Array(d).fill(0);v[0]=a;v[i+1]=1;forms.push(v);}
 });
 const out=calc(p,poly,forms,f===2&&sizes.includes(p)?p:0);
 const c=sizes.reduce((s,k)=>s+choose(f+k,k-1)-k,0);
 if(out.t!==c)throw Error(JSON.stringify(out));
 console.log([p,f,sizes,out.t,out.s,out.ct]);
}
```

## Arbitrary overlaps on a graph: the surviving block is its line graph

The complete-star statement extends to every simple graph on named coordinate vertices. Keep each coordinate direction x_v. On each edge e={i,j}, choose a subset of s_e nonzero slopes in F_p and also keep x_j+a x_i for those slopes. An empty subset can be discarded. Here each edge is an incomplete or complete prime subline counting its two coordinate directions. Let G_* be the graph of **complete** edges, meaning s_e=p−1. The same Smith formula holds with total k equal to the vertex count plus Σ_e s_e and with

    c = Σ_e [binom(f+s_e+1,s_e)−(s_e+1)],
    s = p · rank_Fp(I + adjacency(line graph of G_*))  if f=2; otherwise 0.

Both sizes and patterns of overlap matter. On F4^4 with three complete edges, a star gives 5 mod-64, 8 mod-32, 8 mod-16. A path on the same four coordinates gives 9 mod-64 and 12 mod-16. They have equal index 2^102. A triangle on three coordinates also has rank-one edge coupling, although its complete-edge graph is not a star.

**Local splitting with cycles allowed.** Off-anchor functions on an edge sum to R_e(x_i,x_j). If the whole tuple is a normalized relation, evaluate at the two-coordinate point and subtract its two one-coordinate evaluations. All other contributions cancel, giving
R_e(x_i,x_j)=R_e(x_i,0)+R_e(0,x_j).
Thus each edge's slope functions and its own two unary compensators form a relation on its prime subline. Conversely these local tuples merge precisely by adding their compensators at each coordinate vertex. The edge functions determine their unary compensators uniquely, and once these are fixed there is no independent normalized singleton relation. Hence the local relations form a direct sum before pairing, all remaining last-digit by the slice proof.

**Line-graph pairing.** If f≥3 or there are no complete edges the pairing vanishes by the previous degree argument. Otherwise each complete edge can independently supply every profile in the same p-dimensional nondegenerate complementary exponent space U. Such a profile repeats at all p+1 marked directions of its edge panel. The s_e=p−1 off-vertex directions of a complete edge therefore contribute −1 times the pairing on U, while each named vertex contributes the pairing of the sums of incident profiles. Let B denote the unsigned vertex-edge incidence matrix of G_*. The complete-edge coefficient matrix is B^T B−I; for a simple graph this equals I+adjacency of its line graph, since an edge has two endpoints and distinct edges have at most one in common. Incomplete edges and lower-weight exponents contribute only to the radical. Tensoring with the nondegenerate pairing on U gives rank p·rank(B^T B−I). This mechanism covers cycles as well as trees, but does not cover directions supported on three or more coordinates or multiple sublines with non-prime slope systems.

For a star, B^T B−I is the all-ones matrix, so the earlier rank-one coupling is a special case. For a three-edge path over F2 this matrix is invertible, producing the contrast above. This gives a concrete graph dictionary for the shared-label gluing, not a recipe for the much larger ordinal problem.

Additional full-board checks can be run after the replay above by appending this block (adapted from the same Lagrange elimination routine):

```js
{
const cases=[
 [2,[1,1],4,[[0,1,1],[0,2,1],[0,3,1]],1],
 [2,[1,1],4,[[0,1,1],[1,2,1],[2,3,1]],3],
 [2,[1,1],3,[[0,1,1],[1,2,1],[0,2,1]],1],
 [2,[1,1,0],3,[[0,1,1],[1,2,1],[0,2,1]],0],
 [3,[1,0],3,[[0,1,2],[1,2,2],[0,2,2]],1],
 [3,[1,0],3,[[0,1,2],[1,2,1],[0,2,2]],1],
 [3,[1,0],3,[[0,1,1],[1,2,1],[0,2,1]],0]
];
for(const [p,poly,d,edges,rank] of cases){
 const f=poly.length,forms=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>+(i===j)));
 for(const [i,j,r] of edges)for(let a=1;a<=r;a++){const v=Array(d).fill(0);v[i]=a;v[j]=1;forms.push(v);}
 const out=calc(p,poly,forms,p*rank);
 const c=edges.reduce((s,[i,j,r])=>s+choose(f+r+1,r)-(r+1),0);
 if(out.t!==c)throw Error(JSON.stringify(out));
 console.log([p,f,d,rank,out.t,out.s,out.ct]);
}
}
```

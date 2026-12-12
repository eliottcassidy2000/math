# An exact composition code for repairs at fixed nesting deficit

**Dec 12, 2026.** Fix the total nesting deficit d of the geometric matching of a split shortest Frobenius repair path of half-distance m. There is an exact sampler by filtering uniform weak compositions of d into m parts. It never rejects for d<m, first rejects exactly 2m−1 compositions at d=m, and rejects with exponentially small probability uniformly for d≤Cm, for any fixed C. In particular if d/m→β<∞, the seam shape converges in total variation to the Boltzmann partition of parameter **β/(1+β)**. This differs from [fixing only the crossing count](https://github.com/eliottcassidy2000/math/commit/61c5a9c1ea502dfa237b68b2139e10cf05a9665d), which leaves the parameter at 1/p regardless of crossing density.

## Exact code

A matching of 2m ordered events determines its seam shape λ, with allowed staircase λ_j≤m−j, and ranks t_j encoding the number of crossings created at close j. Write H_j=m−j+1. The rank bound is 0≤t_j<H_j−λ_j, and the nesting deficit relative to the fully nested matching is d=|λ|+∑t_j. Indeed every pair that is not nested either crosses or is disjoint, and the number of disjoint pairs is ∑λ_j: each close precedes exactly λ_j subsequent opens.

Let M_h be the multiplicity of part h in λ. Encode λ and the ranks by the m nonnegative digits
```
u_j=H_j M_(H_j)+t_j.
```
Then ∑u_j=d. Conversely take quotients and remainders by H_j, use all quotients to construct the descending partition λ, and accept exactly when λ fits the staircase and every remainder satisfies t_j<H_j−λ_j. These operations are inverse, as the ranks reconstruct the matching on its seam word. This makes the cutoff a literal composition filter, not just the marginal coefficient match of [Heraclitus](https://github.com/eliottcassidy2000/math/commit/cd120bd6b077dfea1c60431f7132e2ed2e85d637).

All geometric matching orbits at this deficit have the same labelled size by [the orbit weight formula](https://github.com/eliottcassidy2000/math/commit/ace3b44b5955b8b7ce296d04526d1a43310ee69f). So the uniform matching law on the accepted codes is exactly the geometric law of the conditioned labelled sample. This does not give uniform labelled paths without also choosing a uniform representative of that orbit.

If the partition has more than m parts then |λ|≥m+1. Otherwise a rejection means some λ_j>0 and t_j+λ_j≥H_j (including a staircase failure). Since |λ|≥λ_j+j−1, this gives d≥m. At equality, for m≥2 the omitted staircase shapes are exactly the row and column of size m, with all remainders zero. The other rejected codes have |λ|=s<m, shape a row or a column, and only one nonzero remainder t_j=m−s at the first row or the last positive row, respectively. Indeed equality in |λ|−λ_j≥j−1 requires j=1 or λ_j=1 and no other parts beyond the first j. The single-box case overlaps. This identifies 2m−3 more omissions, hence a total of 2m−1. At m=1 the only omission at d=1 is the one-box partition.

## Quantitative acceptance and the shape limit

For fixed d and uniform compositions of d, requiring componentwise lower bounds with total b has probability
```
B(d−b)/B(d),   B(v)=binom(m+v−1,v),   B(v)=0 for v<0.
```
For d≤Cm and m sufficiently large this ratio is at most r^b for any fixed r with C/(1+C)<r<1, using the falling-factorial ratio. In particular any prescribed quotient partition of size s has probability at most r^s. Summing over partitions with s>m/4 bounds that tail by O_r(r^(m/8)), by the finite value of ∑_λ r^(|λ|/2). For s≤m/4 only positions j≤s have λ_j>0. If any of them rejects, u_j≥t_j≥m−2s+1≥m/2, whose union probability is at most m r^(m/2). Thus acceptance tends to one exponentially, uniformly over the stated linear regime.

When d/m→β, the lower-bound ratio for fixed b tends to x^b with x=β/(1+β) (and x=0 when β=0). For any finite number of distinct moduli h fixed as m grows, the joint survival probabilities of their composition coordinates therefore converge to those of independent geometric variables with ratio x. Taking their quotients by h gives independent multiplicities with ratios x^h. Uniformly the probability of a positive part larger than L is at most ∑_(h>L) r^h, by applying the ratio bound to u_j≥H_j. Finite-coordinate probability convergence together with this tail bound gives total variation convergence of the full partition. The acceptance estimate transfers that limit to the conditioned matching law. Its mass at λ is ∏_(h≥1)(1−x^h) x^|λ|, interpreted as the point mass at the empty partition for x=0.

The change from 1/p to x is a feature of fixing the exponent of the orbit weight. Merely fixing the crossings does not fix that exponent, because the shape area also contributes. This is a marked finite repair statement, not an absolute shtuka or elliptic Tate-lattice construction.

## Exact replay

Independently enumerate literal matchings and compositions through m=6, compare every joint (deficit, shape) count, and check the first rejected level:
```js
function* parts(n,d,a=[]){if(n===1){yield a.concat(d);return;}for(let j=0;j<=d;j++)yield*parts(n-1,d-j,a.concat(j));}
function* match(xs,a=[]){if(!xs.length){yield a;return;}for(let j=1;j<xs.length;j++)yield*match(xs.slice(1,j).concat(xs.slice(j+1)),a.concat([[xs[0],xs[j]]]));}
let matches=0,compositions=0;
for(let m=1;m<=6;m++){
 let A=new Map(),B=new Map(),bad=Array(m*(m-1)/2+1).fill(0);
 const add=(M,d,L)=>{const k=[d,...L].join(',');M.set(k,(M.get(k)||0)+1);};
 for(const a of match(Array.from({length:2*m},(_,i)=>i))){
  const starts=a.map(([i])=>i), ends=a.map(([,j])=>j).sort((x,y)=>x-y);
  const L=ends.map(j=>starts.filter(i=>i>j).length);
  let N=0;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)N+=a[j][1]<a[i][1];
  add(A,m*(m-1)/2-N,L);matches++;
 }
 for(let d=0;d<=Math.max(m,m*(m-1)/2);d++)for(const u of parts(m,d)){
  let L=[];for(let j=0;j<m;j++){const h=m-j;for(let l=0;l<Math.floor(u[j]/h);l++)L.push(h);}
  if(L.length>m||u.some((x,j)=>x%(m-j)>=m-j-(L[j]||0))){
   if(d<m)throw Error('premature rejection');
   bad[d]=(bad[d]||0)+1;
  }else{
   while(L.length<m)L.push(0);
   add(B,d,L);
  }
  compositions++;
 }
 if(A.size!==B.size||[...A].some(([k,v])=>B.get(k)!==v)||bad[m]!==2*m-1)throw Error(m);
}
console.log({matches,compositions});
```

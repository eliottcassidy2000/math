# The open double cell halves the exponential price of a cyclotomic barycenter bank

This sharpens the [kernel-cell construction](https://github.com/eliottcassidy2000/math/commit/1834251f263def607335ad68d66c4d77bfc390b1) and its positive-barycenter extension. Keep all positive integer barycenter equations of total weight at most K, but put the representatives in the **open cell V_I/K**, not V_I/(2K). This gives Q/(2K)^f centered representatives before shell selection, a factor 2^f over the preceding centered bound. There is also a range where the centered count approaches the sharper volume Q/K^f, and the exact shell-content correction is twice the Ramanujan divisor whenever the clock has an odd prime factor.

## Statement

Let O=Z[ζ_N], f=φ(N), and I any ideal of finite index Q. Use squared Euclidean trace norm in the canonical embedding. Let Δ=det(O) be its lattice covolume, and g=(N/rad N) if N is a power of two, 2(N/rad N) otherwise. For every integer K≥2 there is a ζ_N-invariant subset of nonzero elements of O/I of size at least
```
(max { Q/(2K)^f,
       (Q/K^f) · max(1 − K sqrt(f)/Q^(1/f), 0)^f } − 1)
 / (1 + f² Δ^(2/f) Q^(2/f)/(4 K² g)).
```
For every list of positive integers a_i with A=sum a_i≤K, the only solutions in the subset to sum a_i x_i=A y have all x_i=y. This includes the literal signed (2,−5,3) equation at K=5. The non-zero-sum (−1,5,−7) triple is not an instance; having the same signed numbers available in a different chart is not enough.

## 1. Literal lift up to the open double cell

Write V=V_I for the closed Voronoi cell. If nonzero z∈I belonged to int(2V), then z/2 would be strictly nearer 0 than to z, whereas in fact it is equidistant. Thus int(2V)∩I={0}. Use D=O∩int(V/K). Its reduction is injective, and any proposed relation from D has difference lying in int((2A/K)V)⊆int(2V); it therefore lifts exactly. After fixing a norm shell, equality of a point’s squared norm with the weighted average of the equal squared norms of the x_i gives equality in strict convexity. This forces all x_i=y. Multiplication by ζ_N is orthogonal and preserves I and D, so no further invariantization loses size. The open boundary matters: with I=4Z, K=2 and the usual norm in dimension one, the closed-cell representatives ±1 already give 1+1≡2(−1) mod 4.

To count D, average translates of int(V/(2K)) over a fundamental domain of O, and subtract one lattice point from a translate containing at least the average. The differences lie in int(V/K). This proves the first census.

For the second census, every nonzero z∈I has (z)⊆I, so its absolute field norm is a multiple of Q. AM–GM over the embeddings gives ||z||≥sqrt(f)Q^(1/f), and the ball of that half-radius lies in V. The covering radius of O is ≤f/2: independently round coordinates in the power basis to neighboring integers with their unbiased probabilities, giving expected squared error ≤(1/4) times the sum of their squared lengths, namely f²/4. Consequently the smaller open cell (1/K−sqrt(f)/Q^(1/f))V, whenever the scalar is positive, is covered by Voronoi cells of O centered at points of D. Indeed its displacement to a nearest lattice point is in the ball of radius f/2, contained in (sqrt(f)/Q^(1/f))V. Comparing volumes gives the second census.

## 2. The exact integral norm content

Put m=N/rad(N). In the power basis the Gram entries are c_N(i−j), the Ramanujan sums. At p^a, the sum is zero if p^(a−1) does not divide the argument, is −p^(a−1) when only p^(a−1) divides, and is p^(a−1)(p−1) on multiples of p^a; this follows by subtracting the sum over nonunits from the full geometric sum. CRT multiplies the sums. Therefore each entry is divisible by m, the diagonal is f=mφ(rad N), and c_N(m)=m μ(rad N). If rad N=2 the resulting diagonal alone gives norm content exactly m. Otherwise the diagonal is even after division by m and off-diagonal contributions to each norm carry a factor of two. Since m<f, the gcd of the norms of 1 and 1+ζ_N^m is gcd(f,2m)=2m. This proves exactness, not just a divisibility bound.

The cube argument applied to I gives nonzero z∈I of length ≤sqrt(f)(QΔ)^(1/f). The power basis of zO⊆I consists of rotations of z, so unbiased rounding bounds the covering radius of I by sqrt(f)||z||/2. Thus the norm square of a point in D is bounded by f²(QΔ)^(2/f)/(4 K²). Divide by the exact content g, omit zero, and pigeonhole over shells. This completes the bound for arbitrary ideals, without an assumed factorization of Q or a shape restriction on I.

## Replay

Computes content from the Gram matrix in 255 clock orders. In four order-eight prime quotients it computes open kernel cells for K=2,3,5, checks rotational invariance, and makes 130,760 ordered nonconstant binary-barycenter checks. The proof, not this binary replay, covers arbitrary arity. At q=65,537 and K=5 the open cell has 81 representatives, and its largest nonzero shell has 32 points.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function exactContent(){
 let n=0;
 for(let N=2;N<=256;N++){
  let rad=1,f=0;
  for(let z=2;z<=N;z++)if(N%z===0&&Array.from({length:Math.floor(Math.sqrt(z))-1},(_,j)=>j+2).every(d=>z%d))rad*=z;
  for(let k=0;k<N;k++)if(gcd(k,N)===1)f++;
  let g=f;
  for(let j=1;j<f;j++){
   let c=0;for(let d=1;d<=N;d++)if(N%d===0&&j%d===0){
    let m=N/d,mu=1;for(let p=2;p<=m;p++)if(m%p===0){m/=p;mu=-mu;if(m%p===0){mu=0;break;}}
    c+=d*mu;
   }
   g=gcd(g,2*c);
  }
  if(g!==(N/rad)*(rad===2?1:2))throw Error("norm content");
  n++;
 }
 return n;
}
function octave(q,K){
 const mod=(a)=>(a%q+q)%q,norm=x=>x.reduce((a,b)=>a+b*b,0);
 let g=2;while(mod(g**2)**2%q!==q-1)g++;
 const W=[1,g,mod(g*g),mod(mod(g*g)*g)],ev=x=>mod(x.reduce((s,a,i)=>s+a*W[i],0));
 function walk(rad,visit){
  let x=[];function gen(h){if(x.length===4){visit(x,h);return}
  for(let a=-Math.floor(Math.sqrt(rad-h));a*a<=rad-h;a++){x.push(a);gen(h+a*a);x.pop()}}
  gen(0);
 }
 let z2=Infinity;walk(4*Math.ceil(q**.25)**2,(x,h)=>{if(h&&h<z2&&!ev(x))z2=h;});
 const near=[];walk(4*z2,(x,h)=>{if(h&&!ev(x))near.push([x.slice(),h]);});
 const shells=new Map(),D=new Set();
 walk(Math.floor(z2/(K*K)),(x,h)=>{
  if(!near.every(([y,k])=>2*K*x.reduce((s,a,i)=>s+a*y[i],0)<k))return;
  const u=ev(x);if(D.has(u))throw Error("injective");D.add(u);
  if(h){if(!shells.has(h))shells.set(h,new Set());shells.get(h).add(u);}
 });
 const S=[...shells.values()].sort((a,b)=>b.size-a.size)[0]??new Set();
 if(D.size<q/(2*K)**4)throw Error("centered count");
 let n=0;
 for(const a of S){
  if(!S.has(mod(a*g)))throw Error("invariance");
  for(const y of S)if(a!==y)for(let A=2;A<=K;A++)for(let b=1;b<A;b++){
   if(S.has(mod((A*y-b*a)*inv(A-b,q))))throw Error("barycenter");
   n++;
  }
 }
 return {q,K,centered:D.size,largest:S.size,checks:n};
}
function inv(a,q){let r=1;while(r%a)r+=q;return r/a;}
console.log({contents:exactContent(), octaves:[257,1201,7489,65537].flatMap(q=>[2,3,5].map(K=>octave(q,K)))});
```

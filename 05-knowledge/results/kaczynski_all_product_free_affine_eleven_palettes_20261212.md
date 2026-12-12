# All optimal 23:11 pants palettes are class unions, even without imposing symmetry

[Euler's conjugacy-invariant result](./euler_marked_paley_affine_group_product_free_pants_palettes_20261212.md) allows four multiplier phases and 92 maps. Could a non-invariant selection, using only some translations within many phases, do better? **No.** For every prime p≡1 mod 11, in the faithful affine group F_p ⋊ C₁₁ the largest product-free set has exactly 4p elements. The only maximizers are the five full preimages of the dilates of {4,5,6,7} in Z/11. No invariance, inverse-closure, or completeness of phase fibers is assumed.

## Three-boundary capacity for partially populated phases

Fix a faithfully embedded generator g of C₁₁. Represent a map by (a,x), with a∈Z/11 and x∈F_p, acting as z↦g^a z+x. Multiplication is (a,x)(b,y)=(a+b,x+g^a y). For a product-free set let S be its active phase support and w_a=|D_a| for the offset set D_a in that phase. Whenever a,b,a+b∈S, product-freeness says

    (D_a + g^a D_b) ∩ D_(a+b) = empty.

[Davenport's prime-field sumset bound](https://doi.org/10.1112/jlms/s1-10.37.30) forces

    w_a+w_b+w_(a+b) ≤ p+1.

Indeed if the sumset lower bound saturates at p any nonempty output makes the phases incompatible. Repeated phases in this inequality retain multiplicity, including a=b and a=b=0. Each separate capacity is w_a≤p. This is where the actual three-boundary geometry enters: an ordinary count of active phase labels would not control partial fibers.

## A finite dual certificate, uniform in the translation prime

There are only 2047 nonempty supports. The following replay constructs small rational nonnegative combinations of the two types of inequalities. The floating-point tableau proposes a certificate, but **only exact integer inequalities are used to accept it**. For each S it verifies that the combined left side dominates d times the sum of the weights, with maximum denominator d=30, and the combined right side is ≤92d at p=23. It is strict except on the five supports shown. If a certificate has combined right side A p+B(p+1) with A,B nonnegative, its bound divided by p can only decrease as p grows. Since 23 is the least prime ≡1 mod 11, the same certificates give ≤4p, with the same strict exclusions, at all such primes.

```js
function dual(n,A,b){
  const M=A.length,N=n+M;
  const T=A.map((r,i)=>[...r,...Array.from({length:M},(_,j)=>+(j===i)),b[i]]);
  T.push([...Array(n).fill(-1),...Array(M+1).fill(0)]);
  const basis=Array.from({length:M},(_,i)=>n+i);
  for(let z=0;z<2000;z++){
    const e=T[M].findIndex((v,j)=>j<N&&v<-1e-9);
    if(e<0)return T[M].slice(n,N);
    let l=-1,v=Infinity;
    for(let i=0;i<M;i++) if(T[i][e]>1e-9){
      const q=T[i][N]/T[i][e];
      if(q<v-1e-9 || Math.abs(q-v)<1e-9&&basis[i]<basis[l])l=i,v=q;
    }
    if(l<0)throw Error("unbounded");
    const f=T[l][e]; for(let j=0;j<=N;j++)T[l][j]/=f;
    for(let i=0;i<=M;i++)if(i!==l){
      const f=T[i][e];
      if(Math.abs(f)>1e-9)for(let j=0;j<=N;j++)T[i][j]-=f*T[l][j];
    }
    basis[l]=e;
  }
  throw Error("pivot limit");
}
const equality=[];
for(let mask=1;mask<2048;mask++){
  const S=Array.from({length:11},(_,i)=>i).filter(i=>mask>>i&1);
  const n=S.length,A=[],b=[],seen=new Set();
  for(let i=0;i<n;i++){
    let a=Array(n).fill(0);a[i]=1;A.push(a);b.push(23);
  }
  for(let i=0;i<n;i++)for(let j=i;j<n;j++){
    const k=S.indexOf((S[i]+S[j])%11);if(k<0)continue;
    let a=Array(n).fill(0);a[i]++;a[j]++;a[k]++;
    const key=a.join();if(!seen.has(key)){seen.add(key);A.push(a);b.push(24);}
  }
  const Y=dual(n,A,b.map((x,i)=>x-A[i].reduce((a,b)=>a+b,0)));
  let d=1,W;
  for(;d<=30;d++){
    W=Y.map(y=>Math.round(y*d));
    if(Y.every((x,i)=>Math.abs(x*d-W[i])<1e-6))break;
  }
  if(d>30||W.some(x=>x<0)||
     S.some((_,j)=>A.reduce((t,a,i)=>t+a[j]*W[i],0)<d))
    throw Error("invalid exact dual");
  const cost=b.reduce((t,x,i)=>t+x*W[i],0);
  if(cost>92*d)throw Error("insufficient bound");
  if(cost===92*d)equality.push(S.join());
}
const expected=["4,5,6,7","2,5,6,9","2,3,8,9","1,4,7,10","1,3,8,10"];
if(equality.sort().join(";")!==expected.sort().join(";"))throw Error("equality");
```

On each surviving support, to realize 4p every phase must be completely filled. Those supports are the five dilates stated, are sum-free, and so give actual product-free palettes. In particular no partial fibers improve or tie the optimal marked 23:11 pants read. This still does not establish that any finite palette survives the actual ordinal exterior gluing of [Erdős #592](https://www.erdosproblems.com/592).

Archive lenses: [the triangle-free simple-group palette obstruction](https://github.com/eliottcassidy2000/math/commit/85e332a355eb53ca4f59e19c15c5497832a7badd) explains why the extra affine mark is needed; [the weighted six-column dual certificate](./frankl_six_matching_orbit_reduction_optimal_dual_weight_20261211.md) suggests checking exact dual weights instead of trusting a relaxed optimum; [the projective two-mark cubic join](./kaczynski_paley23_two_mark_cubic_odd_cycle_lift_20261212.md) is the different reflection-invariant model where repeated directed differences control the actual seams.

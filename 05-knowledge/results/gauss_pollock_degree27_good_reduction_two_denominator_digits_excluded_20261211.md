# Good outer reduction forces at least three Pollock denominator digits

In the degree-27 opposite-composition chart with monic integral inner u and outer w of degrees 9 and 3, and w̄ squarefree, **at least one of the two degree-≤13 reads has a coefficient of valuation ≤−3**. Use the full nine ordered chart labels in each relative fiber and the known degree bound ≤11 on the read difference. This strengthens [Cauchy's one-digit obstruction](https://github.com/eliottcassidy2000/math/commit/bac6af2c) by one. Charts with colliding outer reductions or nonintegral monic factors are not covered. Pollock's conjecture remains open.

We use Cauchy's facts that all roots lie in a common unramified extension in this chart, and that ū=v³. The first and second label triples reduce to roots of −X³+X²+1 and −X³+X²+2 of splitting types 1+2 and 3; both traces are 1. No difference of two distinct roots of either triple lies in F₃: for the quadratic pair it is negated by Frobenius, a cross difference is nonrational, and in the cyclic irreducible triple a nonzero rational difference would give three translates with trace zero. Consequently no two distinct ordered-pair differences differ by a nonzero element of F₃, since the two root fields intersect in F₃. A nonconstant affine map cannot send one whole root triple to the other either: the ratio of two differences would belong to F₉∩F₂₇=F₃, making an affine F₃-line of trace zero.

## 1. Two digits would force nine triple clusters

Assume maximum denominator depth two, and put K_j=9k_j. In one relative fiber, distinct roots t,s satisfy v₃(t−s)≤2 because some actual chart label difference is a unit. A reduction cluster has cardinality a multiple of three, by ū=v³. If some K_j′ is a unit on the cluster, then K_j(t)≡0 mod 9 forces all points to share the next digit; at depth two the same read is affine and injective on the third digit. Thus that cluster has at most three points.

Otherwise both K_j′ vanish mod 3 on the cluster. Write t=a+3z with a chosen actual cluster root. Expansion of K_j mod 27 reads k_j(t) mod 3 as a polynomial f_j(z̄) of degree ≤2. The first digits z̄ are distinct, because the pair of read labels is injective. If the cluster has at least six points, both polynomials must be quadratic or else a nonconstant linear map sees too many labels, while a constant read allows at most three total pairs. At most six points can fit (two preimages per chart label).

To rule out six, write f(z)=A(z−μ)²+C and g(z)=B(z−ν)²+D. Their two reflections preserve the six points with no fixed points, since each label occurs exactly twice. The axes are distinct, or the paired labels would repeat. The product translates by τ=2(ν−μ)≠0 and has two three-point orbits. Each reflection interchanges the two orbits (an involution of an odd orbit has a fixed point). Thus on each translation orbit either chart reads all three labels. Summing that quadratic along the orbit gives −Aτ²=−Bτ²=1. Hence A=B and g−f is linear with slope −Aτ. Translation by τ changes the difference read by −Aτ²=1, impossible by the label-field observation. Thus every cluster is a triple and there are nine distinct cluster residues.

## 2. Deep and shallow clusters; both nonintegral options fail

In a cluster the first digit after the residue is either common to all three roots (deep), or has three distinct values (shallow). Indeed any unit derivative of K forces the common digit; if both derivatives vanish, the degree-two read of that digit is injective as a pair. Equality of u on the roots implies u′(a)≡0 mod 9 at each cluster representative: in shallow clusters use t=a+3z mod 27 with u^[2] divisible by 3; in deep clusters use t=a+9z mod 81 and a unit third-digit difference. The nine residues and degree ≤8 give u′∈9O[T] by the Vandermonde matrix, so u^[2]∈9O[T] as well.

In a shallow cluster the three distinct next digits satisfy a depressed cubic, by expanding u mod 81 as in Cauchy's argument. They sum to zero. In a deep cluster use expansion mod 243: 9u′(a) times a unit third-digit difference is zero, so (u′/9)(a)≡0 mod 3. Its reduction is monic of degree eight (u is monic of degree nine), so at least one cluster must be shallow.

If both reads have depth two, both K_j are primitive and vanish at all nine cluster residues, with degrees ≤13. Each is simple at ≥5 residues. At a common simple cluster both reads would be affine injective on the third digit, giving a forbidden affine identification of the two label triples.

If the other read has depth one, it is constant on a deep cluster by integral-coefficient Lipschitz after multiplying by 3. At a shallow cluster its reduced label is affine in the three next digits; a nonconstant affine read would have sum zero, whereas a full chart triple has trace 1. Thus it is constant on every cluster, and constancy of reduced labels implies constancy of actual labels (the reductions are distinct). The primitive 3k_j then vanishes to multiplicity at least three at every residue, by reducing the monic product of each cluster's three roots. This is impossible at degree ≤13.

## 3. The other read cannot be integral either

If the other read k is integral it is constant on each residue cluster. Reducing again preserves multiplicity three in k̄−its label; the derivative of k̄ therefore vanishes to order at least three at each of nine residues (characteristic three kills the cubic derivative). Its derivative is identically zero, so k̄=h³ with deg h≤4. On each v-level, h sees all three roots of the corresponding reduced label cubic, permuted by cube-root Frobenius. The other chart, of depth two, has its primitive reduction equal to that of ±9(k₂−k₄), so degree ≤11; it vanishes at all nine residues and has repeated roots at every shallow cluster. Hence only one or two cluster residues can be shallow.

This shallow set is Frobenius invariant. For the irreducible label chart, each cluster residue has Frobenius orbit length divisible by three, because the integral h-value already does. For the label chart of type 1+2 the finite F₃ test below shows that w̄ must be irreducible, which again makes every orbit length divisible by three through its v-value. Neither allows a nonempty Frobenius-invariant subset of size at most two. This excludes maximum depth two.

### Exact finite step

For clarity, the finite test runs through the 27 monic cubics v, the 27 monic cubics w with squarefree w(v) and w̄, and all 243 polynomials h of degree ≤4. In the free rank-three algebra over F₃[U]/w given by v(T)=U, multiplication by h must have characteristic polynomial the specified monic label cubic. Counting reduced coefficient triples gives 18 possibilities for each chart. All 18 of the 1+2 chart have w irreducible; all 18 of the irreducible chart have one rational outer root (this last count is not needed for exclusion).

```js
(function(log){
 const mod=x=>(x%3+3)%3;
 const plus=(A,B)=>A.map((a,i)=>mod(a+B[i]));
 const scale=(A,c)=>A.map(a=>mod(c*a));
 const Z=[0,0,0],one=[1,0,0],U=[0,1,0];
 const coeff=(i,n)=>Array.from({length:n},(_,j)=>Math.floor(i/3**j)%3);
 const eq=(A,B)=>A.every((x,i)=>x===B[i]);
 function product(A,B,w){
  const C=Array(5).fill(0);
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)C[i+j]+=A[i]*B[j];
  for(let i=4;i>=3;i--)for(let j=0;j<3;j++)C[i-3+j]-=C[i]*w[j];
  return C.slice(0,3).map(mod);
 }
 function trim(f){while(f.length&&!f.at(-1))f.pop();return f;}
 function rf(a,b){a=a.slice();const v=b.at(-1)===2?2:1;
   for(let i=a.length-1;i>=b.length-1;i--){const t=mod(v*a[i]);for(let j=0;j<b.length;j++)a[i-b.length+1+j]=mod(a[i-b.length+1+j]-t*b[j]);}
   return trim(a);
 }
 function sq(f){let a=f,b=trim(f.slice(1).map((x,i)=>mod(x*(i+1))));while(b.length)[a,b]=[b,rf(a,b)];return a.length===1;}
 function cubic(v,w,h){
  const H=[];
  let x=[one,Z,Z];
  const red=[plus(U,scale(one,-v[0])),scale(one,-v[1]),scale(one,-v[2])];
  function shift(x){return [0,1,2].map(i=>plus(i?x[i-1]:Z,product(x[2],red[i],w)));}
  for(let j=0;j<3;j++){
    let z=x,col=[Z,Z,Z];
    for(const a of h){col=col.map((u,i)=>plus(u,scale(z[i],a)));z=shift(z);}
    H.push(col);x=shift(x);
  }
  const tr=plus(plus(H[0][0],H[1][1]),H[2][2]);
  let v2=Z,det=Z;
  for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)v2=plus(v2,plus(product(H[i][i],H[j][j],w),scale(product(H[i][j],H[j][i],w),-1)));
  for(const [i,j,k,s] of [[0,1,2,1],[1,2,0,1],[2,0,1,1],[0,2,1,-1],[1,0,2,-1],[2,1,0,-1]])
    det=plus(det,scale(product(product(H[0][i],H[1][j],w),H[2][k],w),s));
  return [scale(det,-1),v2,scale(tr,-1)];
 }
 const targets=[[[2,0,0],Z,[2,0,0]],[[1,0,0],Z,[2,0,0]]],sol=[[],[]];
 for(let V=0;V<27;V++)for(let W=0;W<27;W++){
  const v=coeff(V,3),w=coeff(W,3);
  if(!sq([...w,1]))continue;
  // If v' is linear, avoid its critical value at a root of w. If constant, require nonzero.
  if(v[2]===0&&v[1]===0)continue;
  if(v[2]){
    const x=mod(-v[1]*(2*v[2]));
    const y=mod(x**3+v[2]*x*x+v[1]*x+v[0]);
    if(!mod(y**3+w[2]*y*y+w[1]*y+w[0]))continue;
  }
  for(let H=0;H<243;H++){
    const h=coeff(H,5),s=cubic(v,w,h);
    for(let j=0;j<2;j++)if(s.every((A,i)=>eq(A,targets[j][i])))sol[j].push([v,w,h]);
  }
 }
 const hist=sol.map(A=>A.reduce((g,[v,w,h])=>{
  let l=0;for(let x=0;x<3;x++)if(!mod(x**3+w[2]*x*x+w[1]*x+w[0]))l++;
  g[l]=(g[l]??0)+1;return g;
 },{}));
 if(JSON.stringify(hist)!=='[{"0":18},{"1":18}]')throw Error(JSON.stringify(hist));
 log(hist);
})(console.log);
```

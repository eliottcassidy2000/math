# The exact fixed-star budget for a binary tournament spectral divisor

[Cauchy's one-star law](https://github.com/eliottcassidy2000/math/commit/f6c589fe799252b47e37d9599d5c1bc14cc56894) gives the common divisor of all one-vertex extensions. [Gauss's random-sibling calculation](https://github.com/eliottcassidy2000/math/commit/76c360cb39b0a7de6c7bfac801e8c6ffeba2829e) instead samples stars. Here the question is a worst-case design: choose literal binary stars once, independently of the old board, and read only the ordinary gcd of their outputs.

**Exactly n stars are necessary and sufficient for n labeled old vertices, for every n≥2.** One old vertex requires two stars. The optimal banks look different in the two parities: in even order use zero and a basis modulo the all-ones vector; in odd order use a basis lying on an affine hyperplane with an even-weight normal.

## Dictionary and exact decoder

Work over F₂, with B an alternating matrix (equivalently a binary flip mask relative to a fixed tournament reference), c the all-ones vector and ε=n mod 2. Write det(XI−B)=X^ε P_B² and let M be the monic polynomial of smallest degree with M(B)c=0. Let R=(XI−B)⁻¹. The one-star law writes the half-characteristic output as

    P_new(x) = D (M + xᵀ N),   N = M R c,   D = X^ε P_B / M.

The vector N has polynomial entries. No irreducible dividing M divides every entry of N: the recurrence for Rc identifies M with its reduced common denominator (equivalently, Cauchy's numerator surjectivity gives a linear combination of entries of N equal to 1). Hence a bank succeeds exactly when its monic residuals M+xᵀN have gcd 1.

The one scalar identity used here is cᵀRc=ε/X. For odd powers, B^(2j+1) is alternating since its quadratic value at v equals the quadratic value of B at B^j v. For k>0, cᵀB^(2k)c=(B^k c)ᵀ(B^k c)=cᵀB^k c, since over F₂ a coordinate square is the coordinate itself. Repeated halving gives zero for every positive exponent, proving the identity at infinity. In even order probes x and x+c therefore have identical outputs. In odd order M is divisible by X.

## Upper bound

**Even order:** take zero and e₁,…,eₙ₋₁. A common irreducible would divide M by the zero probe and divide the listed coordinates of N by the rest. Since cᵀN=0 it would also divide the last coordinate, impossible.

**Odd order, n≥3:** set w=e₁+e₂ and take e₁, e₂, e₁+e₃,…,e₁+eₙ. These form a basis; each has pairing 1 with w. A common irreducible f dividing M is again impossible. If f does not divide M, take a root α of f. The residual equations say xᵀ(Rc)(α)=1 at every basis probe, forcing (Rc)(α)=w. But α≠0 and cᵀ(Rc)(α)=1/α, whereas cᵀw=0. The evaluation is of the reduced vector fraction N/M, so it is valid even if the full matrix resolvent has a pole at α.

## Lower bound: realize the missed witness

If the probe list has a nonzero perpendicular vector w, the following constructions give a common residual factor X in the indicated cases.

* For even-weight w≠c, choose a coordinate vector t outside its support. Set B=wtᵀ+twᵀ. Then Bc=w and Bw=0, with c,w independent. Thus M=X² and N=Xc+w, so every listed residual vanishes at zero.
* For w=c of even weight, use B=0: M=X and N=c.
* For odd-weight w in odd order, split the dot-product space as ⟨w⟩ perpendicular to w⊥. On w⊥ choose any nondegenerate alternating bilinear form and let B represent it via the restricted dot product; take B zero on ⟨w⟩. The dot product is nondegenerate on w⊥ and its dimension is even, so this makes B alternating and invertible on that summand. The projection of c onto ⟨w⟩ is w. The vector Rc consequently has a simple pole at zero with residue w; M has exactly one X factor and N(0)=w.

In odd order fewer than n probes always give such a perpendicular w. In even order, if the probes do not span the quotient by ⟨c⟩, choose w nonzero in the dual of that quotient, i.e. an even-weight perpendicular vector. This covers fewer than n−1 probes and all dependent lists of length n−1.

The remaining even-order case has n−1 probes forming a quotient basis. Take the unique even-weight w with xᵀw=1 on all listed probes; it is nonzero. Construct an invertible alternating B with Bw=c as follows. Choose v with cᵀv=1, put the standard nondegenerate alternating form on ⟨w,v⟩, and any nondegenerate alternating form on a complement to ⟨w⟩ in ker(cᵀ), making the two summands orthogonal for this new form. The new form pairs w with z by cᵀz, so its matrix is the required B. Now M(0)≠0 and (Rc)(0)=B⁻¹c=w. Every listed residual vanishes at zero, even though X does not divide M. This handles n=2 as well. For n=1 the full reports are X and X+1, so a single report cannot have the correct gcd 1.

## What the marked dictionary does and does not buy

These are fixed probes with no free baseline and no decoder other than gcd. The result is not a bound on adaptive requests, arbitrary nonlinear decoding, or unmarked isomorphism classes. It also separates this design from the neighboring [fixed-size parity optimization](https://github.com/eliottcassidy2000/math/commit/9ef0defda0b0b9eaa7c5a0e6395b913235cfa535): **no single activation weight can ever give a universal bank here**, regardless of bank size. For the zero core all such probes have the same parity, hence the same residual X or X+1. The linear span test and the affine pole test are genuinely different constraints.

## Exact finite replay

The replay computes half-characteristic polynomials from matching parity, not from the transfer formula, and compares a fixed bank with the entire star family. It checks 33,866 extensions through n=5 and all 594 one-short banks through n=4.

```js
const deg=p=>31-Math.clz32(p);
function gcd(a,b){
  while(b){
    for(let k=deg(a)-deg(b);k>=0;k=deg(a)-deg(b)) a^=b<<k;
    [a,b]=[b,a];
  }
  return a;
}
function pf(B){
  const n=B.length,dp=new Uint32Array(1<<n); dp[0]=1;
  for(let U=1;U<dp.length;U++){
    const bit=U&-U,v=deg(bit),W=U^bit;
    let z=dp[W];
    for(let N=B[v]&W;N;N&=N-1) z^=dp[W^(N&-N)]<<1;
    dp[U]=z;
  }
  let z=0;for(let i=0,m=n>>1;i<=m;i++) z|=(dp.at(-1)>>i&1)<<(m-i);
  return z;
}
function* lists(size,k,j=0,prefix=[]){
  if(!k){yield prefix;return;}
  for(let a=j;a+k<=size;a++) yield* lists(size,k-1,a+1,prefix.concat(a));
}
for(let n=1;n<=5;n++){
  const edges=[];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
  const N=1<<n;
  const bank=n===1?[0,1]:n%2===0
    ? [0,...Array.from({length:n-1},(_,j)=>1<<j)]
    : [1,2,...Array.from({length:n-2},(_,j)=>1^(1<<(j+2)))];
  const rows=[];
  for(let g=0;g<1<<edges.length;g++){
    const B=Array(n+1).fill(0);
    edges.forEach(([i,j],k)=>{if(g>>k&1){B[i]|=1<<j;B[j]|=1<<i;}});
    const out=[];
    for(let x=0;x<N;x++){
      B[n]=x;
      for(let i=0;i<n;i++) B[i]=(B[i]&(N-1))|((x>>i&1)<<n);
      out.push(pf(B));
    }
    const all=out.reduce(gcd,0);
    if(bank.reduce((z,x)=>gcd(z,out[x]),0)!==all)throw Error([n,g]);
    rows.push({out,all});
  }
  let lower=0;
  if(n<=4) for(const cand of lists(N,bank.length-1)){
    if(!rows.some(({out,all})=>cand.reduce((z,x)=>gcd(z,out[x]),0)!==all))
      throw Error([n,cand]);
    lower++;
  }
  console.log(n,rows.length,rows.length*N,lower);
}
```

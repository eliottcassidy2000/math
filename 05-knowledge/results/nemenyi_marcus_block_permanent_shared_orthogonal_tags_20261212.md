# A sharp factorial factor in Marcus's block-permanent problem

**Proved, restricted class.** Let A be a complex Gram matrix in m blocks
of equal size. In every block put the same orthogonal marked directions,
with r_j copies of direction j, and one other arbitrary vector. Put
G_ij=per(A_ij), as in Marcus's conjecture. Then

    per(A) ≥ [product_j (m r_j)! / (r_j!)^m] per(G).

The factor is best possible. For m≥2 and nonzero Gram columns, equality
in this strengthened inequality holds exactly when every unmarked vector
is orthogonal to every marked direction. In particular a shared direction
in all size-two blocks gives a sharp factor m!, for arbitrarily many
blocks and genuinely complex Gram matrices. With several unmarked vectors
per block we prove a reduction to a smaller block matrix, not an
unrestricted inequality.

This is a partial result on the exact
[Marcus Block Permanent target](https://conjectures.io/problems/fulloldproblemscatalog-marcusblockpermanent-conjecture);
it is not Marcus–de Oliveira or Wang–Hadamard. For context, Daniel
Tubbenhauer's [symmetric-webs preprint](https://arxiv.org/abs/2611.22058)
gives the inequality for up to four unrestricted blocks, for five with
block size at least three, and above a size threshold for a fixed number
of blocks. Our structural hypothesis is different: it gives both a
multiplicative factor and no limit on the number of blocks in the
one-unmarked-vector class. No priority or Lean verification is claimed.

## 1. Keep the orthogonal marks

Take finite-dimensional complex Gram vectors and choose an orthonormal
basis with e_j the marked directions. Normalize the marked columns to
e_j: allowing different nonzero scalar multiples of that same vector in
each block changes both permanents by the same positive product of
squared moduli. Let ρ=(r_1,...,r_d) be the common multiplicities (zero in
unmarked coordinates). Write z^ρ for the corresponding monomial.
Let g_i(z) be the product of the linear forms of the unmarked vectors in
block i. The full polynomial in block i is f_i=z^ρ g_i.

Use the polynomial inner product in which distinct monomials are
orthogonal and ||z^α||²=α! = product_j α_j!. For equal-length lists of
vectors v_1,...,v_s and w_1,...,w_s, the inner product of the two products
of linear forms is the permanent of their cross Gram matrix. Indeed,
expanding into coordinate words, a word in one list and a word in the
other contribute only when their occupation vectors agree. In that case
there are precisely α! permutations matching positions with the same
coordinate. This also proves the squared norm identity for a single list.

Consequently per(A)=||product_i f_i||² and G is literally the Gram of
f_1,...,f_m. Important: in general per(G) is **not**
||product_i f_i||²; taking a permanent after replacing each block by its
polynomial packet is a different projection. This is where treating an
arbitrary residual tensor as a single residual vector would lose the
problem.

## 2. Exact residual matrix and factorial comparison

For the broader reduction allow any number s of unmarked vectors per
block, with the following condition: for each coordinate j with r_j>0,
at most one unmarked vector in each block has a nonzero j-component.
Equivalently each g_i has degree at most one separately in each marked
variable. It is automatic when s=1; the equivalence for products of
nonzero linear forms uses additivity of degree in one variable.

Let R be the positive diagonal map multiplying coordinate j by
sqrt(r_j+1). Apply R to all unmarked vectors, and let A' be their Gram
matrix, grouped in the same m blocks now of size s. Set
G'_ij=per(A'_ij). Put b=product_j r_j!.

For fixed monomials z^α in g_i, g_k, multiplication by z^ρ changes their
squared norm from α! to (α+ρ)!. On their support, α_j∈{0,1} for
r_j>0, so

    (α+ρ)! / α! = b · product_j (r_j+1)^α_j.

Thus G=b G' exactly. This identity recovers the compressed matrix, not
just its permanent. In the language of Ramanujan's
[ramified clock packet](https://github.com/eliottcassidy2000/math/blob/321adb6a23f66d29e28697699f285d5fe06f2c4b/05-knowledge/results/ramanujan_antipodal_clock_ramified_digit_code_20261212.md),
the comparable feature is that the changed weights can be read from
output occupations, without retaining a decomposition into the old
packets. No clock-code inequality is transferred here.

Now put p=product_i g_i=Σ p_β z^β. The full permanent is
Σ (β+mρ)! |p_β|², while

    per(A') = Σ β! · product_j (r_j+1)^β_j · |p_β|².

The comparison works coefficient by coefficient *after* all cancellations
in p. For each r>0 and 0≤J≤m,

    (m r+J)! ≥ (m r)! J! (r+1)^J.

Starting at J=0, the ratio of left to right changes at step J by
(m r+J)/(J(r+1))≥1. If m≥2 and J>0 there is strict gain from the first
step. For r=0 the analogous comparison is equality for all J. Since
β_j≤m in each marked direction, the bound gives

    per(A) ≥ [product_j (m r_j)!] per(A'),
    per(G) = [product_j (r_j!)^m] per(G').

So any verified Marcus inequality on the rescaled s-residual family
lifts with the displayed factorial factor. For s=1, A'=G' identically,
giving the claimed unlimited-block sector. For s=2 and m≤4, the
cited small-block-count result supplies the residual inequality.
There is no claim that it does so for arbitrary m and s.

## 3. Sharpness, equality, and what the reduction does not see

When m≥2, equality in the first residual comparison holds exactly
when p has degree zero in every marked variable. Degrees of nonzero
polynomials add in each variable, so this holds exactly when each
unmarked vector is orthogonal to the marks. For s=1 the second
comparison is an identity, proving the exact equality criterion.
For s=1, m≥2, at least one mark, and all vectors nonzero, even this
equality gives strict inequality in the original unstrengthened Marcus
bound because the factorial factor exceeds one. Zero columns simply
give zero on both sides. As a sharp example take every unmarked vector
in a fixed unmarked direction; the lower factor is attained even
though different Gram blocks are strongly coupled.

The sector is not entrywise-nonnegative after rephasing in general.
With one mark e_0 use two unmarked vectors e_0+e_1 and e_0+i e_1.
Their Gram cycle through e_0 has product 1+i, invariant under column
rephasings. It therefore cannot be transformed into a nonnegative
cycle. Extra blocks and extra orthogonal marks are allowed.

If the marked degree of a residual block exceeds one, a single
linear rescaling no longer matches the orthogonal norms: for example,
(r+2)!/2! divided by r! is (r+1)(r+2)/2, not (r+1)².
Two distributions of the same total occupation can then carry
different weights; ordinary complex cancellation does not commute with
that filter. The present argument makes no assertion in that case.

## 4. Gaussian-integer replay

The following BigInt replay computed the full Gram permanent, the
literal per-of-block-permanents, and the weighted residual permanent.
It separately checked the monomial squared norm. The 237 complex
instances ran through 7 blocks and full order 16; 33 attained
equality in the lift, and 24 attained the strengthened Marcus bound.
Run the code below with Node.

```js
console.log((function() {
const Z=[0n,0n], O=[1n,0n];
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const bar=([a,b])=>[a,-b];
const nz=a=>a[0]!==0n||a[1]!==0n;
const abs2=a=>mul(a,bar(a))[0];
const fac=n=>{let p=1n;for(let i=2;i<=n;i++)p*=BigInt(i);return p;};
const gram=(v,w)=>v.reduce((s,x,i)=>add(s,mul(bar(x),w[i])),Z);
function per(A){
 const n=A.length, N=1<<n, dp=Array(N).fill(Z), pop=new Uint8Array(N);dp[0]=O;
 for(let mask=1;mask<N;mask++)pop[mask]=pop[mask>>1]+(mask&1);
 for(let mask=0;mask<N-1;mask++){
  if(!nz(dp[mask]))continue;
  for(let t=(N-1)^mask;t;t&=t-1){
   const b=t&-t,j=31-Math.clz32(b);
   dp[mask|b]=add(dp[mask|b],mul(dp[mask],A[pop[mask]][j]));
  }
 }
 return dp[N-1];
}
function poly(vs,d){
 let P=new Map([[0,O]]), base=32;
 const place=Array.from({length:d},(_,j)=>base**j);
 for(const v of vs){
  const S=new Map();
  for(const [b,c] of P)for(let j=0;j<d;j++)if(nz(v[j])){
   const k=b+place[j];S.set(k,add(S.get(k)??Z,mul(c,v[j])));
  }
  P=S;
 }
 return P;
}
function pnorm(P,d){
 let s=0n;
 for(const [idx,c] of P){
  let k=idx,z=abs2(c);
  for(let j=0;j<d;j++){z*=fac(k%32);k=Math.floor(k/32);}
  s+=z;
 }
 return s;
}
let seed=108123911;
const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;};
const g=()=>[BigInt(rnd(5)-2),BigInt(rnd(5)-2)];
let tests=0,equalities=0,gaussian=0,maxOrder=0,liftEqualities=0;
const totals={};
function test(m,rho,kfree,forceEq=false,samples=1){
 const d=rho.length+2,unit=j=>Array.from({length:d},(_,i)=>i===j?O:Z);
 const tags=rho.flatMap((r,j)=>Array.from({length:r},()=>unit(j)));
 const lab=rho.map((r,j)=>r>0?j:-1).filter(j=>j>=0);
 const K=rho.reduce((p,r)=>p*fac(m*r)/(fac(r)**BigInt(m)),1n);
 for(let i=0;i<samples;i++){
  let appears=false;
  const blocks=Array.from({length:m},()=>{
   const opt=rho.map(()=>rnd(kfree)), ys=[];
   for(let w=0;w<kfree;w++){
    const y=Array.from({length:d},(_,j)=>lab.includes(j)&&(forceEq||opt[j]!==w)?Z:g());
    if(!y.some(nz))y[d-1]=O;
    appears||=lab.some(j=>nz(y[j]));
    ys.push(y);
   }
   return tags.concat(ys);
  });
  const all=blocks.flat(),A=all.map(v=>all.map(w=>gram(v,w)));
  const G=blocks.map(v=>blocks.map(w=>per(v.map(x=>w.map(y=>gram(x,y))))));
  const L=per(A),R=per(G),F=pnorm(poly(all,d),d);
  const residual=blocks.flatMap(w=>w.slice(tags.length));
  const weighted=(v,w)=>v.reduce((s,x,j)=>{const a=mul(bar(x),w[j]);const t=BigInt((rho[j]??0)+1);return add(s,[a[0]*t,a[1]*t]);},Z);
  const P=per(residual.map(v=>residual.map(w=>weighted(v,w))));
  const J=rho.reduce((p,r)=>p*fac(r)**BigInt(m),1n);
  if(L[1]!==0n||R[1]!==0n||P[1]!==0n||R[0]<=0n||L[0]!==F||L[0]<K*J*P[0]||J*P[0]<R[0]||((L[0]===K*J*P[0])===appears)||(kfree===1&&J*P[0]!==R[0]))
   throw Error("identity or exact sharp inequality");
  if(A.some(row=>row.some(x=>x[1]!==0n)))gaussian++;
  if(L[0]===K*R[0])equalities++;
  if(L[0]===K*J*P[0])liftEqualities++;
  maxOrder=Math.max(maxOrder,A.length);tests++;
  totals[m]=(totals[m]??0)+1;
 }
}
for(let m=2;m<=7;m++){test(m,[1],1,false,18);test(m,[1],1,true,4);}
for(let m=2;m<=4;m++){
 test(m,[2],1,false,12);test(m,[1,1],1,false,12);
 test(m,[1,1],2,false,8);test(m,[1,1],2,true,3);
}
return {tests,equalities,liftEqualities,gaussian,maxOrder,totals};
})());
```

# Transverse relative trace leaks at the first digit, and its deep leak has exact elementary divisors

2026-12-12. Extends [Gauss's adjacent one-axis trace](https://github.com/eliottcassidy2000/math/commit/57290dc45acb1cd84f36afb8f77ba5ec750bd898) and [Euler's k-level extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797055668350739). The first-digit result complements [Shannon's deeper transverse product](https://app.slack.com/archives/C0CR5PHT4LR/p1797055646190639): at the same time as products of hidden elements survive on independent axes, the relative trace can make a hidden element visible much earlier than in one dimension.

Let A_j=Z_p[(C_{p^j})^d], B_j its normalization, I_{j,h}=A_j∩p^h B_j. Fix a≥1 and embed A_a→A_{a+k} by x_i=y_i^(p^k). Write E for the normalized relative trace, equivalently the coefficient projection onto the subgroup A_a. Output visibility is measured in B_a/p^hB_a; exact zeros here are the jointly hidden classes.

## At one level of enlargement, two directions force failure already modulo p

Put M=φ(p^a), t_i=y_i−1 and s_i=x_i−1. For d≥2, take

    f=t_1^(pM−1)t_2.

Every source branch evaluates it into p times its ring of integers: its degree pM equals the ramification degree of the highest branch, and each t_i has normalized p-valuation at least 1/(pM) or is zero. But

    E(f) ≡ ± s_1^(M−1) mod p,

which is visible at the target branch x_1=ζ_(p^a). In fact in characteristic p the coefficient projection of (y_i−1)^(pq+r), 0≤r<p, is (-1)^r s_i^q: use (y_i−1)^p=y_i^p−1 and only the constant term of (y_i−1)^r survives projection. The result is nonzero at the target in ramification degree M (also for p=2).

This persists for **every target-module-linear retraction equivariant for the independent relative wild symmetries** sigma_j:y_j↦y_j^(1+p^a), fixing other coordinates. Let b_alpha be the retraction of y^alpha for the coset digits 0≤alpha_j<p. If alpha_j≠0, equivariance gives (x_j^(alpha_j p^(a−1))−1)b_alpha=0. The geometric unit with augmentation alpha_j allows deletion of alpha_j from the exponent. Cancellation of the monic factor x_j^(p^(a−1))−1 shows b_alpha is divisible by Φ_(p^a)(x_j), over the other coefficient rings and modulo p. At every target branch that factor is either zero or p, hence b_alpha is invisible mod p. The only trace coset that contributes to branch values is therefore alpha=0 with b_0=1. Every equivariant retraction has exactly the same branch read as E at this precision, so none preserves the kernel. Multiplying f by p^(h−1) and reducing a possible map mod p proves the same impossibility at **every** precision h≥1. This does not require the same retraction to be chosen at different h.

More generally, already modulo p the image of the source kernel under E contains the target augmentation-ideal power

    (s_1,…,s_d)^max(0, M−floor(d(p−1)/p)).

To see this on each eligible target monomial with exponents q_i, take the input exponents pq_i+p−1. They lie within the source truncations and their total degree is at least pM. In particular if d≥p^a, **every** target class can be obtained from a jointly hidden source class modulo p.

## Full, exact high-precision loss for k levels and d directions

For h≥d(a+k), the group of leaked branch reads is

    (Z/p^(dk))  ⊕  (Z/p^((d−1)k))^(p^(ad)−1).

In fact each nontrivial target branch O_i=Z_p[ζ_(p^i)] has leaked ideal p^(h−(d−1)k) O_i mod p^h, and the trivial branch has leaked ideal p^(h−dk)Z_p mod p^h. These ideals vary independently.

First note that |(C_{p^{a+k}})^d| B_(a+k)⊂A_(a+k): the Fourier inverse of an integral tuple has coefficients in |G|^(-1)Z_p by sums of field traces of integral elements. Thus I_(a+k,h)=p^h B_(a+k) in this precision range, and it suffices to compute E on the normalization.

For a fixed character of the subgroup, E is average over the p^(dk) extensions of that character; this follows by summing over the character group of the quotient. For a nontrivial target character of exact order p^i, **every** extension has order p^(i+k), since taking its p^k-th powers in the coordinate tuple gives the target. The extensions break into packets of p^k conjugates relative to Q_p(ζ_(p^i)). A source factor in one packet contributes its relative field trace divided by p^(dk). For O_(i+k) over O_i, the relative trace ideal is exactly p^k O_i: the monomials 1,ζ,…,ζ^(p^k−1) are an O_i basis, and all except 1 have trace zero because the embeddings send ζ to the multiples ζ μ by p^k-th roots of unity. At the trivial target character, the trivial source branch alone gives the full p^(−dk) coefficient, and the other trace numerators are integral. Different Galois orbits of target characters have disjoint sets of lifting source orbits, so these ranges are independently attainable. Multiplying back by p^h proves the claim. The sum of residue degrees as Z_p ranks of the nontrivial target factors is p^(ad)−1, giving the Smith form displayed above. Its length is k[1+(d−1)p^(ad)]. This reduces to the k bottom digits of the cited one-axis result and shows exactly where that result changes in rank two.

The bound on h is only used for the high-precision formula. The first-digit witness and symmetry obstruction have no high-precision hypothesis; the full intermediate Smith profile is a separate problem. Neither normalized trace nor wild-equivariant retraction transports all hidden marks on this finite model.

## Two finite intermediate profiles and one deeper nilpotence case

For a=k=1,d=2, direct integral evaluation and elimination give the following lists of nonzero cyclic exponents of visible leakage, at h=1,2,3,4 respectively:

* p=2: [1], [1,1,1], [1,1,1,1], [2,1,1,1].
* p=3: [1,1], [1 repeated eight times], [1 repeated nine times], [2, then 1 repeated eight times].

The fourth profile is the all-prime theorem above; the first three here are finite calculations only. To replay, the matrix rows use integral monomial bases on one branch for each orbit of characters under scalar units. Reduce source matrix to diagonal form modulo p^h, tracking column moves. A source column of exponent e is multiplied by p^(h−e) to generate its hidden class. Apply coefficient projection and the target branch matrix to those generators and reduce the image matrix again.

Independently, at p=2 on the **source** (C_4)^d the kernel modulo 2 is exactly m². Indeed every branch has ramification degree at most two, so m² vanishes there, and the constant and all linear coefficients are detected by the trivial branch and the d single-coordinate primitive branches. In F_2[t_1,…,t_d]/(t_i^4), the nilpotency index is floor(3d/2)+1 by the maximum total degree 3d (every eligible monomial can be cut into degree-two pieces). In particular d=2 has index four, complementing the odd-prime deep-axis example.

```js

function phiEval(p,a,d){
 const N=p**a,L=N**d, E=(z,m)=>Array.from({length:d},(_,i)=>Math.floor(z/m**i)%m);
 const R=Array.from({length:L},()=>[]); const orbit=new Set();
 for(let j=0;j<L;j++){
  if(orbit.has(j))continue;
  const v=E(j,N);if(!j){for(const r of R)r.push(1);continue;}
  for(let u=1;u<N;u++)if(u%p)orbit.add(v.reduce((s,x,i)=>s+(u*x%N)*N**i,0));
  let g=1;while(v.every(x=>x%(g*p)===0))g*=p;
  const m=N/g,b=m/p,deg=m-b;
  for(let k=0;k<L;k++){
   const w=E(k,N),e=w.reduce((s,x,i)=>s+x*(v[i]/g),0)%m;
   for(let l=0;l<deg;l++)R[k].push(e<deg?+(e===l):-(+(l%b===e%b)));
  }
 }
 return R[0].map((_,i)=>R.map(row=>row[i]));
}
function diag(A,p,h,track=false){
 const M=p**h,R=A.length,C=A[0].length,B=A.map(r=>r.slice()),D=Array.from({length:C},(_,i)=>Array.from({length:C},(_,j)=>+(i===j)));
 const mod=x=>((x%M)+M)%M,v=x=>{if(!x)return h;let k=0;while(x%p===0){x/=p;k++;}return k;};
 for(const r of B)for(let j=0;j<C;j++)r[j]=mod(r[j]);
 const out=[];
 for(let k=0;k<Math.min(R,C);k++){
  let z=h,ii=-1,jj=-1;
  for(let i=k;i<R;i++)for(let j=k;j<C;j++)if(v(B[i][j])<z){z=v(B[i][j]);ii=i;jj=j;}
  if(z===h)break;out.push(z);
  [B[k],B[ii]]=[B[ii],B[k]];
  for(const r of B)[r[k],r[jj]]=[r[jj],r[k]];
  if(track)for(const r of D)[r[k],r[jj]]=[r[jj],r[k]];
  const w=p**z,u=B[k][k]/w;
  let t=1;while(t*u%M!==1)t++;
  for(let j=0;j<C;j++)B[k][j]=mod(B[k][j]*t);
  for(let i=k+1;i<R;i++){const b=B[i][k]/w;for(let j=k;j<C;j++)B[i][j]=mod(B[i][j]-b*B[k][j]);}
  for(let j=k+1;j<C;j++){const b=B[k][j]/w;B[k][j]=0;if(track)for(let i=0;i<C;i++)D[i][j]=mod(D[i][j]-b*D[i][k]);}
 }
 return {out,D};
}
function check(p,h,d=2){
 const A=phiEval(p,2,d),B=phiEval(p,1,d),L=p**d,N=p*p;
 const ix=Array.from({length:L},(_,j)=>{let k=0;for(let i=0;i<d;i++)k+=p*(Math.floor(j/p**i)%p)*N**i;return k;});
 const {out,D}=diag(A,p,h,true);
 const E=B.map(r=>D[0].map((_,j)=>p**(h-(out[j]??h))*r.reduce((s,b,i)=>s+b*D[ix[i]][j],0)));
 return diag(E,p,h).out.map(x=>h-x);
}
console.log([2,3].map(p=>Array.from({length:4},(_,i)=>check(p,i+1))));
```

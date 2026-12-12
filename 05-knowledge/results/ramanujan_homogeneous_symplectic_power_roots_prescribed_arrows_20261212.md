# Higher power roots with a prescribed arrow on a homogeneous nilpotent primary

Fix an even finite field K of size q and D=2^a≥2. Let N be alternating self-adjoint for a nondegenerate symplectic K-form B (alternating self-adjoint means B(v,Nv)=0 for all v). Suppose all its Jordan chains have equal length r≥2, with d>0 chains. This note counts, on the actual labeled space, alternating self-adjoint T such that T^D=N and Tp=z, for **every** prescribed p,z. This extends [Euler's homogeneous square count](https://github.com/eliottcassidy2000/math/commit/f281119ae874fe65a390c5ec9e8dd550ddd5b88b) and differs from [Shannon's socle count](https://github.com/eliottcassidy2000/math/commit/1b945e0c38cab04f7eaf7f933939b27ab2595c64), which allows mixed lengths at D=2 but only kernel marks. This is a theorem at the symplectic primary layer, not a higher-power reduction for arbitrary physical graph targets.

## Exact count

If 2D does not divide d, there are no roots. Otherwise put c=d/D, R_s=K[x]/x^s, S_s=K[y]/y^(Ds) with x=y^D, and set

    W_s = |Sp_d(R_s)| / |Sp_c(S_s)|
    E_s = (q^d-1)(q^(d-1)-q) q^((s-1)(d-1)).
    
Here |Sp_(2j)(K[x]/x^s)| = q^(j²+(s−1)j(2j+1)) ∏_(i=1)^j(q^(2i)−1). On the original space R_r^d there is a unique balanced R_r-form β whose x^(r−1)-coefficient recovers B, with x acting as N. Write β also for its reductions.

If p=0, the answer is W_r for z=0 and zero otherwise. For p≠0, let v be the minimum x-valuation among the coordinates of p. Reject unless z belongs to x^v R_r^d. Divide both by x^v to obtain P,Z in R_s^d for s=r−v; P is primitive. The answer is W_r/W_s times the following count at precision s:

| Reduction of the arrow | Additional condition | Count at s |
| --- | --- | ---: |
| Z primitive | P,Z independent modulo x and β(P,Z)=0 in R_s | W_s (q^d−q^c)/E_s |
| s=1, Z=0 | none | W_s (q^c−1)/(q^d−1) |
| s>1, Z in x R_s^d | For w=Z/x in R_(s−1)^d, w,P independent modulo x and β(w,P)=0 in R_(s−1) | W_s (q^d−q^(d−c)) q^(c−1)/E_s |

All other cases give zero. In the last row independence forces Z to have valuation exactly one. A primitive arrow can only preserve valuation or rise by exactly one, no matter how high the exponent D is; zero is the truncated rise at the last digit. The divided pairing is essential: over F₂ with r=2,D=4,d=8, in a symplectic R_r-basis take P=e₁. Outputs x e₂ and x f₁ have identical lengths and independent divided residues, but the first has 24,159,191,040 roots and the second has none. For this same target a legal primitive-to-primitive arrow such as e₁→e₂ has 15,854,469,120 roots of the 258,744,936,038,400 unmarked roots.

## Proof

A chain of T of length aD+b (0≤b<D) gives b chains of length a+1 and D−b of length a, omitting empty chains. Since r≥2 this forces every length of T to be Dr. The same coefficient-pairing construction as for R_r now turns V into S_r^c with an alternating, nondegenerate S_r-form. Indeed all powers of an alternating self-adjoint map are alternating: push half the power to each input, leaving either B(w,w) or B(w,Tw). For a balanced K-form on a free truncated polynomial module, its ring-valued lift is obtained by taking the coefficient of u^i to be B(u^(s−1−i)·,·); nondegeneracy follows from the perfect multiplication-and-top-coefficient pairing. A symplectic basis over the local ring exists by splitting off hyperbolic pairs with unit pairing, so c must be even. Conversely restrict scalars in a standard S_r-form: take its coefficient along y^(D−1) in the R_r-basis 1,y,…,y^(D−1). This form is alternating and perfect over R_r and gives a model. Thus Sp_d(R_r) is transitive on roots, stabilizer Sp_c(S_r). The same statement at s=1 is for the single **full length-D model type**, not for all roots of zero. Reduction maps the orbit onto that model's orbit at s; fibers are equal since symplectic changes lift by lifting a symplectic basis (or correcting the Gram matrix one digit at a time). The kernel per digit in rank 2j has q^(j(2j+1)) elements from JX symmetric, giving the group order used above.

At precision s the orbit of an ordered pair with independent residues and zero β-pairing has size q^((s−1)d) E_s. For fixed first vector, the second lies in its free orthogonal hyperplane and avoids its residue line. This set is one orbit: choose two dual vectors from the surjective map given by pairing with the two independent vectors, adjust their mutual pairing to zero by adding a multiple of one first vector, then complete the resulting two hyperbolic pairs. This is the isotropic pair instance of [Schlichting's local-ring Gram orbit lemma, §2](https://doi.org/10.1112/S0010437X25102856); the count does not require a stable-rank or infinite-field assumption.

For the model T=y, T modulo x has kernel dimension c. A primitive P outside this kernel gives an independent pair (P,TP) modulo x: a nonzero scalar dependence would be a nonzero eigenvalue of a nilpotent map. Its pairing vanishes by alternation. Each root gives q^((s−1)d)(q^d−q^c) pairs, giving the first count by double counting. At s=1, count the q^c−1 nonzero kernel inputs instead.

For a one-digit rise at s>1, choose a lift w of Z/x. The condition TP=Z is equivalent to existence of such a lift with T^(D−1)w=P. In the forward direction, T^(D−1)w−P is in ker T; and T^(D−1)(x^(s−1)V)=ker T, so an adjustment in the last digit kills it. The reverse direction follows from T^D=x. For any root admitting the arrow there are exactly q^((D−1)c) such adjustments (including zero once a valid lift is chosen). Every pair (w,T^(D−1)w) with primitive second vector has independent residues: on the residue nilpotent, w is outside the kernel of its (D−1)-st power. Both are paired to zero. There are q^((s−1)d)(q^d−q^(d−c)) such pairs per root, since that residue power has rank c. The prescribed w modulo x^(s−1) has q^(d−1) orthogonal lifts if the lower pairing vanishes, and none otherwise. Multiplying the pair count by q^(d−1) and dividing by q^((D−1)c) gives the last row.

## Dictionary and boundary

The [truncated cyclic-axis session](https://github.com/eliottcassidy2000/math/commit/c055a762d432041fde71e6a595dfe8eae709b3ba) distinguishes a primitive from a surviving lower-order image before doing a diagonal restriction. The transferable step is lifting a divided mark and counting its ambiguity, not its cohomology or its odd-characteristic detection result. The local-ring symplectic source makes that lift an orbit count rather than a guess from the leading grade. Here the objects are homogeneous corrected primaries; the operation is a power-of-two root with one marked transport; the invariant is the divided balanced pairing at visible precision. Single valuations forget that pairing, and truncation forgets the top lift. This is a finite ramified coefficient-ring model, not an absolute shtuka. Mixed target chain lengths beyond the socle require orbit data across nonfree blocks and are not covered. For a primary λ+N already in this symplectic model, subtract λ^(1/D) from the root and from the output along p.

## Exact replay

The following JS checks all 131,580 nonzero canonical model inputs in four parameter sets, the pair populations, and exact group-order divisions. It does not enumerate the large orbit of conjugate roots.

```js
function counts(D,r,c){
 const d=D*c,Q=2n, pow=k=>Q**BigInt(k);
 const sp=(n,s)=>{let j=n/2,w=pow(j*j+(s-1)*j*(2*j+1));for(let i=1;i<=j;i++)w*=pow(2*i)-1n;return w};
 const W=s=>sp(d,s)/sp(c,D*s), ans=[];
 for(let s=1;s<=r;s++){
 const den=(pow(d)-1n)*(pow(d-1)-Q)*pow((s-1)*(d-1));
 const A=W(s)*(pow(d)-pow(c));
 const B=W(s)*(pow(d)-pow(d-c))*pow(d-1-(D-1)*c);
 if(A%den||B%den)throw Error("integrality");
 ans.push([W(s),A/den,s===1?W(s)*(pow(c)-1n)/(pow(d)-1n):B/den]);
 }
 const n=D*r,mask=(1<<n)-1,L=1<<(n*c);
 const lowest=x=>x?31-Math.clz32(x&-x):n;
 const Rval=p=>Math.floor(Math.min(...p.map(lowest))/D);
 function pair(p,z){
 let result=0;
 for(let i=0;i<c;i+=2)for(let j=0;j<n;j++)for(let k=0;k<n-j;k++)
  if((j+k)%D===D-1)result^=(((p[i]>>j)&(z[i+1]>>k)&1)^((p[i+1]>>j)&(z[i]>>k)&1))<<Math.floor((j+k)/D);
 return result;
 }
 function indep(p,z){const m=(1<<D)-1;return z.some(a=>a&m)&&p.some((a,i)=>(a^z[i])&m)}
 let keep=0,rise=0,zero=0,checks=0;
 for(let k=1;k<L;k++){
  let p=Array.from({length:c},(_,i)=>(k>>(i*n))&mask),z=p.map(a=>(a<<1)&mask),v=Rval(p),s=r-v;
  p=p.map(a=>a>>(v*D));z=z.map(a=>a>>(v*D));
  if(indep(p,z)&&!pair(p,z)){if(v===0)keep++}
  else if(Rval(z)===r&&s===1){if(v===0)zero++}
  else if(s>1&&Rval(z)===1){
   const w=z.map(a=>a>>D);
   if(!indep(w,p)||pair(w,p)%2**(s-1))throw Error("bad rise");
   if(v===0)rise++;
  }else throw Error("bad canonical arrow");
  checks++;
 }
 const local=2**((r-1)*d);
 if(keep!==local*(2**d-2**c)||rise+zero!==local*(2**c-1))throw Error("populations");
 return {D,r,c,checks,keep,rise,zero,counts:ans.map(a=>a.map(String))};
}
console.log([counts(2,2,2),counts(4,1,2),counts(4,2,2),counts(8,1,2)]);
```

# All Smith profiles of two-dimensional Paley quotients

Let p≡3 mod 4 be prime and d=(p−1)/2. Contract any codimension-two additive F_p-subspace of F_(p^h) in a Paley tournament, with odd h≥3, using signed arc sums, not majority arcs. All entries have common p-adic content exactly p^((h−3)/2). After that factor is removed, the **complete list of possible Smith profiles** in the encompassing integer conference family is
    r=s(d+2−s),        1≤s≤(d+1)/2,
    (multiplicity of 1,p,p²,p³,0) =
    (r, (p²−1−2r)/2, (p²+3−2r)/2, r−2, 1).
Every listed profile is realized by actual Paley quotients whenever p^(h/2)>p·2^p. For smaller h this classifies the possible profiles, not necessarily which subspaces realize every one. In the original unnormalized matrix, multiply each nonzero entry of its Smith diagonal by p^((h−3)/2). This extends [Fermat's conference converse](fermat_paley_elliptic_conference_quotient_20261211.md) and [Ramanujan's cubic quotient Smith calculation](tournament_dictionary_paley_elliptic_trace_quotient_smith_powers_20261211.md). Fermat independently obtained the [flat-profile rank-to-Smith rule](fermat_conference_integral_smith_and_nonfield_impostor_20261211.md); the new steps are the rank classification, exact common content, and field realization.

## 1. The quotient's entire common power of p

For a two-dimensional quotient V choose projective representatives r_i and let C_ij=χ(det(r_i,r_j)) with χ the quadratic character over F_p. As in the conference converse, C^T C=pI. A projectively odd weight with ray values t has additive transform at the representative functional det(r_i,·) equal to τ_p (Ct)_i, where τ_p is the quadratic Gauss sum and χ(−1)=−1. This is obtained by summing the nonzero scalar multiples on each ray first.

For the original quotient, these same additive transforms are τ_(p^h)χ_(p^h)(y_i) on the dual 2-plane U^⊥ under the trace pairing. Both Gauss sums are pure imaginary and have absolute values p^(h/2), √p respectively (also following from [the finite-field Gauss-sum identities](https://grothendiecksga.com/read/sga4.5/en/VI_1.html)). Their ratio is ±p^((h−1)/2). The conference identity now gives
    t_original = p^((h−3)/2) C^T ε,    ε_i∈{±1}.
Write t=C^T ε after normalization. Every entry t_i is odd and |t_i|≤p because it sums p signs. Also Σt_i²=p(p+1). If all entries were divisible by p, their absolute values would all be p, violating this norm identity. Thus the normalized matrix is nonzero mod p and the content exponent is exact.

Conversely each sign vector gives a normalized skew integer translation matrix B with B²=pJ−p³I by the same Fourier calculation. Its reduced kernel is the nonzero binary form
    F(X,Y)=Σ_i ε_i det(r_i,(X,Y))^d  over F_p.
This holds on all V by Euler's criterion and the homogeneity of the ray values.

## 2. A two-generator ideal classifies all modular ranks

The rank r of B mod p is the dimension of the translate span of F. Polynomials have individual degrees below p, so evaluation on V is injective on them. Apply this also to the translation variables in the Taylor formula: the translate span is the direct sum of derivative spaces of each order. Ordinary derivatives and Hasse derivatives have the same spans since d<p.

Here is the short characteristic-safe apolar argument. In S=F_p[D_X,D_Y], let I be the homogeneous ideal of constant-coefficient differential operators killing F. The quotient R=S/I is finite graded, and its degree k piece has precisely the derivative rank at order k. Pairing a degree k operator with one of degree d−k by applying their product to F gives a perfect pairing: any nonzero derivative polynomial of degree d−k has a nonzero factorial-weighted coefficient, detected by a complementary monomial operator. Consequently the socle of R is one-dimensional at degree d and has no lower part.

The Koszul complex on D_X,D_Y with coefficients in R has H_0 of dimension one and H_2 equal to the socle, also of dimension one. Its Euler characteristic as a finite vector space complex is zero, so H_1 has dimension two. From 0→I→S→R→0, H_1 is I/(D_X,D_Y)I: the induced map from this quotient to S/(D_X,D_Y) vanishes. Thus I has two minimal homogeneous generators, of degrees s≤u. They are coprime because R is finite, hence form a regular sequence (in two variables, coprimality makes the second generator a nonzerodivisor modulo the first). The Hilbert polynomial of R is (1+…+T^(s−1))(1+…+T^(u−1)); the top degree d gives s+u=d+2 and the total dimension is su. This is also the classical [binary apolar complete-intersection mechanism](https://link.springer.com/article/10.1007/s10208-020-09474-9), with the factorial check here ensuring it applies over F_p.

Every s in the range is realized by signs. Start with column j of C, replace its unique zero by +1, and flip any s−1 other signs. Mod p the resulting F is a sum of d-th powers of s distinct projective linear forms with nonzero coefficients: before flips the contribution of the unmodified column has ray values p times a basis vector and vanishes mod p. Each flip adds a nonzero multiple of one new power. At derivative order k the factorization through evaluations at the s projective points has rank min(k+1,s,d−k+1), by projective Vandermonde and the nonzero weights. At least one side of the factorization has full s-rank because s≤(d+2)/2. Summing again gives s(d+2−s).

## 3. The integral comparison spends its two powers separately

Over Z_p on the sum-zero lattice H, B_H²=−p³I, so the Smith multiplicities at exponents i and 3−i agree: B_H and p³B_H⁻¹ differ by a unit. On the full lattice the image mod p contains a degree-d translate F; on H only differences of translates occur, and they span exactly the positive-order derivatives. For that equality use the Taylor polynomial of the difference, recovering every nonconstant coefficient by finite-grid evaluation. Thus the rank on H drops by one. Both the 0 and 3 multiplicities on H are r−1, and the middle ones are (p²+1−2r)/2 each.

The quotient BZ_p^(p²)/BH is cyclic of order p² because the kernel of B is the constant line; in the coordinate sum, that line maps to p²Z_p. Passing from H/BH to H/BZ_p^(p²) therefore drops the total of its valuation layers by precisely two. The latter is the torsion of the whole cokernel (the remaining coordinate sum is free). The number of positive factors drops by one, by the mod-p rank computation. Every exponent has even multiplicity in the full nonzero Smith diagonal, since alternating forms split into 2-by-2 blocks over a DVR by clearing around an entry of minimum valuation. The number of exponent-3 factors on H was odd; the full number must be even, so the third valuation layer also drops. Each layer can only drop under a quotient, since it induces a surjection on p^(j−1)C/p^j C. Those two drops spend the whole budget; the second layer is unchanged. This gives the displayed Smith counts. At all other primes there is no torsion, by B²=−p³ on H and the cyclic comparison of p-power order.

## 4. Every profile occurs on actual field planes for large odd h

Choose a dual 2-plane spanned by 1 and a∉F_p, with ray representatives 1 and a−t for t∈F_p. Up to the common sign from the Gauss-sum ratio, ε is the quadratic sign pattern on these rays. Given any desired p-bit pattern on a−t, expand its indicator as 2^(−p)∏_t(1+ε_tχ_(p^h)(a−t)). For a outside the prime field this is the exact indicator. Summed over the whole field, the empty term gives q/2^p for q=p^h; the nonempty character sums for a subset S have absolute value at most (|S|−1)√q by the Weil character-sum bound for its squarefree product of distinct linear factors. Removing the p excluded a costs at most p. Thus the number of realizing a is at least q/2^p−(p/2)√q−p, strictly positive under √q>p·2^p. The ray at 1 has positive sign. If necessary multiply the entire dual plane by a nonsquare to flip every sign, which also handles the harmless common Gauss-sum sign and either value at that ray. This realizes every projective conference sign profile in sufficiently large odd extension degree. It does not claim every exact profile occurs for cubic fields.


## 5. Exact frequency of the minimum Smith profile

The minimal rank r=d+1 occurs exactly when s=1, equivalently the nonzero form F is a single d-th power of a linear form times a scalar, since one linear differential operator annihilates it. Such a form vanishes on one projective ray j, and on the p others its values have the same absolute residue up to quadratic sign. The odd ray weights in [−p,p] are the unique odd lifts of each nonzero residue. Thus the weight at j is ±p and all p other weights have the same odd absolute value b. The exact norm Σ t_i²=p(p+1) gives b=1. Conversely, for each ray j the four vectors
    t = ± C^T e_j ± p e_j
(with signs independent) all occur: take ε=±e_j±C e_j, a sign vector. Hence exactly 4(p+1) sign profiles at any p attain the minimum, even without identifying converse. For p≥7, their unique weight of absolute value p exceeds 2√p, giving a direct exclusion from the cubic Hasse range. For p=3,7,11 an independent enumeration gives 16,32,48 such profiles.

For a fixed p and uniformly chosen a∉F_p in the large-odd-extension construction (with the ray at 1 held fixed), the section-4 character-sum estimate gives uniform sign frequencies in the limit h→∞. Global reversal pairs the two signs on the held ray, so the minimum-profile proportion tends to 4(p+1)/2^(p+1). This describes the marked plane construction, not a distribution assertion under any a priori unmarked-isomorphism quotient.

Replay: all 36 extremal-generator-degree profiles for p=3,7,11,19,23,31,43 by direct derivatives; six full modular Smith checks. Separately recovering the cubic quotient directly as a finite-field signed sum checks the previously reported cubic special case, not the classification of actual small-degree planes.

<details><summary>Node.js exact replay</summary>

```js
const assert=require("node:assert/strict");
let profiles=0,smith=0;
for(const p of [3,7,11,19,23,31,43]){
 const d=(p-1)/2,N=p*p,mod=x=>(x%p+p)%p,R=Array.from({length:p+1},(_,i)=>i===p?[0,1]:[1,i]);
 const qr=new Set(Array.from({length:d},(_,i)=>(i+1)**2%p));const chi=x=>{x=mod(x);return x===0?0:qr.has(x)?1:-1;};
 const C=R.map(([a,b])=>R.map(([u,v])=>chi(a*v-b*u)));
 const pow=(a,n)=>{let z=1;for(let j=0;j<n;j++)z=mod(z*a);return z;};
 const bin=[[1]];for(let n=1;n<=d;n++)bin.push(Array.from({length:n+1},(_,j)=>mod((bin[n-1][j-1]||0)+(bin[n-1][j]||0))));
 function rank(A){
  let r=0;for(let j=0;j<A[0].length;j++){
   let i=A.findIndex((row,k)=>k>=r&&row[j]!==0);if(i<0)continue;
   [A[i],A[r]]=[A[r],A[i]];
   const inv=pow(A[r][j],p-2);
   for(let k=r+1;k<A.length;k++){const a=mod(A[k][j]*inv);for(let i=j;i<A[k].length;i++)A[k][i]=mod(A[k][i]-a*A[r][i]);}
   r++;
  }return r;
 }
 const M=p**4,m=x=>(x%M+M)%M;
 function egInv(x){let a=x,b=M,s=1,t=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}assert.equal(a,1);return m(s);}
 function sm(A){A=A.map(row=>row.map(m));const n=A.length,c=[0,0,0,0,0];
  const v=x=>{let e=0;while(e<4&&x%p===0){x/=p;e++;}return e;};
  for(let k=0;k<n;k++){let ei=k,ej=k,e=4;
   choose:for(let i=k;i<n;i++)for(let j=k;j<n;j++){const z=v(A[i][j]);if(z<e){e=z;ei=i;ej=j;if(!z)break choose;}}
   if(e===4){c[4]+=n-k;break;}c[e]++;
   [A[ei],A[k]]=[A[k],A[ei]];
   for(let i=k;i<n;i++)[A[i][ej],A[i][k]]=[A[i][k],A[i][ej]];
   const d=p**e, inv=egInv(A[k][k]/d);for(let j=k;j<n;j++)A[k][j]=m(A[k][j]*inv);
   for(let i=k+1;i<n;i++){const t=A[i][k]/d;if(t)for(let j=k;j<n;j++)A[i][j]=m(A[i][j]-t*A[k][j]);}
  }
  return c;
 }

 for(let s=1;2*s<=d+2;s++){
  const eps=C.map((row,i)=>i===0?1:i<s?-row[0]:row[0]);
  const t=R.map((_,j)=>eps.reduce((a,e,i)=>a+e*C[i][j],0));
  const coeff=Array.from({length:d+1},(_,i)=>mod(bin[d][i]*eps.reduce((sum,e,j)=>sum+e*pow(-R[j][1],i)*pow(R[j][0],d-i),0)));
  const h=Array.from({length:d+1},(_,k)=>rank(Array.from({length:k+1},(_,a)=>Array.from({length:d-k+1},(_,b)=>mod(coeff[a+b]*bin[a+b][a]*bin[d-a-b][k-a])))));
  assert.deepEqual(h,Array.from({length:d+1},(_,k)=>Math.min(k+1,s,d-k+1)));
  const r=h.reduce((a,b)=>a+b,0);assert.equal(r,s*(d+2-s));profiles++;
  if(p<=11){
   const f=(x,y)=>x===0?chi(y)*t[p]:chi(x)*t[mod(y*pow(x,p-2))];
   const B=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>f(mod(j%p-i%p),mod(Math.floor(j/p)-Math.floor(i/p)))));
   for(let j=0;j<N;j++)assert.equal(B[0].reduce((a,x,i)=>a+x*B[i][j],0),p-(j===0?p**3:0));
   assert.deepEqual(sm(B),[r,(N-1-2*r)/2,(N+3-2*r)/2,r-2,1]);smith++;
  }
 }
}
console.log({profiles,smith});
```
</details>

# Degree-eight Frobenius support census, except the four-offset middle

2026-12-10. Extends the [degree-six and seven seminar count](https://app.slack.com/archives/C0CR5PHT4LR/p1796938968557109) and [Fermat's missing-support transform](https://github.com/eliottcassidy2000/math/commit/bb14a762ab1437942e79c414fe7b65e270306480). The objects counted are marked linearized pairing maps, not fields or ramified lifts.

Write q for any prime power and Q=q^8. For extension degree eight this resolves **all supports of size other than four**. Two exceptional three-offset cases are as follows, with normalizations having leading coefficient one:

* {0,1,3}: the exact number of three-dimensional kernels is K₃=z_q(Q−1)/(q−1), where z_q=0,2,1 when q is 1,2,0 modulo 3, respectively. There are no larger nonzero kernels. This quantifies the exceptional part beyond the known [Csajbók–Marino–Polverino–Zhou MRD criterion](https://arxiv.org/abs/1807.08774).
* {0,1,4}: the exact number of four-dimensional kernels is K₄=q^4+1, and there are **no** three-dimensional kernels. Every maximal kernel comes from a binomial, not a genuine three-term polynomial.

Relative to the consecutive triple, the counts of invertible maps differ by −q³(Q−1)K₃ and −q³(q²+q+1)(Q−1)K₄, respectively. In the complementary five-offset supports the exact counts follow from the rank transform below. For example over F₂₅₆, the consecutive, {0,1,3} and {0,1,4} triple counts are 5,571,240; 4,530,840; and 5,328,480. The corresponding five-offset counts are 318,855,459,840; 318,722,288,640; and 318,859,898,880.

## First shape: fold the equations to a norm and one quadratic

Put F(X)=X^(q³)+aX^q+bX. It has a three-dimensional kernel in F_Q iff X^(q⁸)−X=G∘F for a monic linearized G of Frobenius degree five. For necessity divide linearized polynomials on the right, then the remainder of smaller degree cannot vanish on all q³ roots unless zero; sufficiency follows because F is separable when b≠0 and every root then belongs to F_Q.

Read exponents in Frobenius degree. From degrees 7,6,5,4,3 downward, the coefficients of G at offsets 4,3,2,1,0 are forced to be
```text
0, −a^(q⁵), −b^(q⁵), a^(q⁵+q³), h = a^(q⁵)b^(q³)+b^(q⁵)a^(q²).
```
The remaining equations, eliminating h from degrees one and zero, are
```text
a^(q⁵+q³+q) = b^(q⁵+q²),
a^(q⁵+q³−1)b^(q+1) = 1,
h b = −1.
```
Both a and b must be nonzero, by the degree-two and constant equations. Divide the first binomial relation by the second in exponent form. This gives a=b^S u with S=q⁴−q³+q²+1 and u^(q+1)=1, since (q+1)S=q⁵+q²+q+1.

Let B=b^(1+q²+q⁴+q⁶), the norm of b to F_(q²), and put z=Bu. Substitution in either binomial relation gives z^(2q−1)=1. For instance the resulting b exponent is (2q−1)(1+q²+q⁴+q⁶) modulo q⁸−1, and the u exponent is −3 modulo q+1. The two contributions to h b are B^q/u and Bu. Thus the constant equation gives z+z^q=−1. These two conditions imply z²+z+1=0 by squaring z^q=−1−z and using (z^q)²=z. Conversely the roots of that quadratic satisfy both conditions exactly when their trace is −1: there are two if q≡2 mod3, one (z=1) in characteristic three, and none if q≡1 mod3.

For each such z there are q+1 choices of u and (Q−1)/(q²−1) choices of b with norm z/u; a is forced. This proves K₃. The count is for distinct kernels because each q³-root set determines its unique monic subspace polynomial.

## Second shape: one more Frobenius iterate forces a two-dimensional bound

If F(X)=X^(q⁴)+aX^q+bX and F(x)=0, apply q⁴-Frobenius and use F(x)^q to substitute for x^(q⁵). Since x^(q⁸)=x, this gives
```text
a^(q⁴+q) x^(q²) + (a^(q⁴)b^q + b^(q⁴)a) x^q + (b^(q⁴+1)−1)x = 0.
```
When a≠0 this bounds the kernel dimension by two. A polynomial with zero leading term also has degree at most q. In the remaining binomial case, the nonzero-root equation is x^(q⁴−1)=−b. It has solutions iff b^(q⁴+1)=1, in which case there are exactly q⁴ roots including zero. This proves both claims about higher nullity.

## Convert kernels to counts, and then to complements

For either shape let A_i count nonzero maps with i-dimensional kernel; A₃=(Q−1)K₃ or A₄=(Q−1)K₄, and the other high-nullity counts are zero. Prescribing one- and two-dimensional kernel subspaces gives the ordinary Moore ranks since offsets 0 and 1 already appear. So
```text
A₂ = [8 choose 2]_q (Q−1) − [3 choose 2]_q A₃ − [4 choose 2]_q A₄
A₁ = [8 choose 1]_q (Q²−1) − (q+1) A₂ − [3 choose 1]_q A₃ − [4 choose 1]_q A₄
A₀ = Q³−1−A₁−A₂−A₃−A₄.
```
Subtracting consecutive counts gives exactly the stated losses. By cyclic shift and reversal every other three-offset support is an arithmetic run: the five gap types of a triple summing to eight are 1,1,6; 2,3,3; 2,2,4; 1,2,5; 1,3,4. The first two use a generator over F_q, the third one over F_(q²), and the two remaining shapes are the ones solved here. Arithmetic-run rank distributions follow from their Moore constraints over the indicated fixed field and subspace inversion. The one- and two-offset rank distributions are the monomial and binomial cases. Finally the missing-support transform uses this full histogram, so all sizes five and larger are covered. Size four is not settled.

As a separate check on the previous degree-seven result, its binary non-progression correction propagates in the opposite direction on the complementary four-offset support, giving 78,516,480 invertible maps versus the consecutive complement's 77,484,224. The code replays that transform as well.

## Replay

Two independent field enumerations exhaust all 65,536 monic coefficient pairs in F₂₅₆ for each exceptional support. The remaining rows use exact integer arithmetic to evaluate the proof's rank and Fourier formulas.

```js
const Q=256;
function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&256)a^=283;}return z;}
function pow(a,k){let r=1;for(;k;k>>=1,a=mul(a,a))if(k&1)r=mul(r,a);return r;}
for(let z=1;z<256;z++)if(pow(z,255)!==1)throw Error("not a field");
const roots=Array.from({length:Q},(_,a)=>Uint8Array.from({length:Q},(_,b)=>mul(a,b)));
const F2=Array.from({length:Q},(_,x)=>pow(x,2));function monic(d){
 const F3=Array.from({length:Q},(_,x)=>pow(x,1<<d)),hist=Array((1<<d)+1).fill(0);
 for(let a=0;a<Q;a++)for(let b=0;b<Q;b++){
  let n=0;for(let x=0;x<Q;x++)if(!(F3[x]^roots[a][F2[x]]^roots[b][x]))n++;
  hist[n]++;
 }return hist;
}
const h3=monic(3),h4=monic(4);
if(h3[8]!==510||h4[8]!==0||h4[16]!==17)throw Error("monic count");
// Count formula follows below.

function count(f,p,k,l=0n){
 p=BigInt(p);const q=p**BigInt(f),r=(p**3n-1n)/(p-1n),g1=(q-1n)/(p-1n),g2=(q-1n)*(q-p)/((p**2n-1n)*(p**2n-p)),a3=(q-1n)*k,a4=(q-1n)*l,g41=(p**4n-1n)/(p-1n),g42=(p*p+1n)*(p*p+p+1n);
 const a2=g2*(q-1n)-r*a3-g42*a4,a1=g1*(q*q-1n)-(p+1n)*a2-r*a3-g41*a4,a0=q**3n-1n-a1-a2-a3-a4;
 const A=[a0,a1,a2,a3,a4];while(A.length<f)A.push(0n);A.push(1n);
 const pr=p**BigInt(f*(f-1)/2);
 const c=A.reduce((s,a,j)=>{let w=((f-j)%2?-pr:pr);for(let i=1;i<=j;i++)w*=p**BigInt(i)-1n;return s+a*w;},0n)/q**3n;
 return [String(a0),String(c)];
}
const sample=[];
for(const p of [2,3,4,5,7,8,9]){const q=BigInt(p)**8n,z=p%3===0?1n:p%3===2?2n:0n;
 const K=z*(q-1n)/BigInt(p-1);sample.push([p,String(K),count(8,p,0n),count(8,p,K),count(8,p,0n,BigInt(p)**4n+1n)]);}
console.log({monicBinaryRootCounts:[h3,h4],sample,f7Binary:[count(7,2,0n),count(7,2,127n)]});
```

## Full antipodal-triple distribution in arbitrary even extension degree

This also gives a closed count beyond extension degree eight, including the case when the short and long Frobenius operators have different fixed fields. [Euler independently gave the involution elimination](https://app.slack.com/archives/C0CR5PHT4LR/p1796939068709689), and [Shannon gave the maximal-kernel path constraint](https://github.com/eliottcassidy2000/math/commit/ffda6651cd1ddf0c67f7ae417d9ef2085503067e). The additional step is descent of the small kernel, which lets the two Moore moments determine the *whole distribution*.

Over F_(q^(2d)) for support {0,s,d}, with 0<s<d, put h=gcd(s,d), D=d/h, P=q^h and Q=P^(2D). Regard the maps as F_P-linear. A genuine trinomial normalized to bar(x)+aτ(x)+bx has bar(x)=x^(q^d), τ(x)=x^(q^s) and a≠0. Involution elimination leaves a nonzero polynomial of τ-degree at most two, so its zero space has dimension at most two over Fix(τ). This is enough if Fix(τ)=F_P. The only other case is Fix(τ)=F_(P²), on which bar is the nontrivial involution. Here any F_P-independent roots of the original trinomial are already F_(P²)-independent: write a proposed relation as u+βv=0 with u,v F_P-combinations of the roots and β∉F_P. Applying bar gives bar(u)+bar(β)bar(v)=0; applying the F_(P²)-linear map −aτ−b gives bar(u)+β bar(v)=0. So v=u=0 and the relation is trivial. Thus the original kernel has dimension at most two over F_P in both cases.

If the leading coefficient is zero, a binomial involving τ can have nullity at most two over F_P. If it is nonzero and a=0, the only high nullity is D, attained by P^D+1 monic binomials. For D=2 this is part of the low-nullity population; for D≥3 define B=(Q−1)(P^D+1), the number of nonzero maps of that nullity. The ranks of the constraints from one or two independent given roots over F_P are one or two: if all two-row minors vanish, the ratio of the roots is fixed by both τ and bar, and so lies in F_P. Writing B=0 for D=2, the full nonzero rank histogram is
```text
A₂ = [2D choose 2]_P (Q−1) − [D choose 2]_P B
A₁ = [2D choose 1]_P (Q²−1) − (P+1) A₂ − [D choose 1]_P B
A₀ = Q³−1−A₁−A₂−B,
```
plus the high-nullity population B when D≥3. All F_q-nullities are obtained by multiplying the F_P-nullities by h. Relative to a unit-step progression over the effective field F_P, the invertible count loses exactly P³[D−1 choose 2]_P B by the Gaussian recurrence. Thus short operators with a larger fixed field do not create any unaccounted intermediate kernels. The complementary-support transform applies to this histogram too.

The following independent replays exercise a short operator with a strictly larger fixed field (binary degree six, short offset two) and a case with a nontrivial common fixed field (binary degree eight, short offset two).

```js
function census(f,poly,s,d){
 const Q=1<<f;
 function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&Q)a^=poly;}return z;}
 function pow(a,k){let r=1;for(;k;k>>=1,a=mul(a,a))if(k&1)r=mul(r,a);return r;}
 for(let a=1;a<Q;a++)if(pow(a,Q-1)!==1)throw Error("field");
 const P=Array.from({length:Q},(_,a)=>Uint16Array.from({length:Q},(_,b)=>mul(a,b)));
 const S=Uint16Array.from({length:Q},(_,a)=>pow(a,1<<s)),D=Uint16Array.from({length:Q},(_,a)=>pow(a,1<<d));
 const hist=Array(Q+1).fill(0);
 for(let a=1;a<Q;a++)for(let b=0;b<Q;b++){let n=0;for(let x=0;x<Q;x++)if(!(D[x]^P[a][S[x]]^P[b][x]))n++;hist[n]++;}
 return hist.map((k,i)=>[i,k]).filter(x=>x[1]);
}
console.log({f6EvenShort:census(6,67,2,3),f8EvenShort:census(8,283,2,4)});
```

## One part of the four-offset middle: two antipodal pairs

For support {0,s,d,s+d} in extension degree 2d, set K=F_(q^d), N=|K|, P=q^gcd(s,d) and σ=x↦x^(q^s) on K. These are exactly the maps A+Bσ on K² with A,B arbitrary 2-by-2 matrices over K, σ applied componentwise. Indeed the two coefficients at opposite offsets give all K-linear maps via x↦a x+c x^(q^d); the other two give another arbitrary such map after composing with the semilinear short Frobenius. Its change-of-basis matrix is absorbed in B.

Define R=(N²−1)²/(N−1), G=|GL₂(F_N)| and G_P=|GL₂(F_P)|. The count is C₀+R·C₁+G·C₂, where
```text
C₀ = G,
C₁ = N²(N−1)(N−(N−1)/(P−1)) + N(N−1)²,
C₂ = 1 + R − (N²−1)N/(P−1) + G(1−1/(P−1)+P/G_P).
```
These are counts for A conditional on B of each rank. Left and right basis changes normalize B to its rank diagonal. For rank one, write A with rows (a,c),(d,e). If e≠0, eliminate the second variable and test the scalar map σ(x)+(a−cd/e)x. Exactly (N−1)/(P−1) bad scalar coefficients have the forbidden norm; there are N²(N−1) choices of c,d,e. If e=0,d≠0, the second row pins x and success is exactly c≠0, giving N(N−1)² possibilities. A zero second row never works.

For rank-two B, normalize it to identity. A=0 works. For A=uvᵗ of rank one, set z=σ(x); any kernel vector is z=t u. Its nonzero existence is the same forbidden-norm condition on the nonzero scalar vᵗσ⁻¹(u), giving (N²−1)N/(P−1) bad rank-one matrices after dividing the presentations by N−1. For A invertible, the kernel consists of fixed vectors of an invertible semilinear map. Any F_P-independent fixed vectors are K-independent: apply the semilinear operator to a shortest K-relation normalized to have one coefficient 1 and subtract, forcing every coefficient into the fixed field. So the dimensions are at most two. There are (N²−1)/(P−1) F_P-lines; each can be killed by G/(N²−1) invertible A. There are G/G_P F_P-planes generated by K-independent pairs, because the pair can be any K-basis and each plane has G_P ordered F_P-bases. Each is killed by exactly one A. The two-dimensional subspace Möbius weights 1,−1,P give the last term in C₂.

Thus, in binary degree eight the two antipodal pairs yield 1,296,460,800 invertible maps at step one or three, and 2,961,100,800 at step two. General four-offset supports not of this form remain separate.

```js
function counts(N,P){
 N=BigInt(N);P=BigInt(P);
 const R=(N*N-1n)**2n/(N-1n),G=(N*N-1n)*(N*N-N),GP=(P*P-1n)*(P*P-P);
 const C0=G,C1=N*N*(N-1n)*(N-(N-1n)/(P-1n))+N*(N-1n)**2n;
 const C2=1n+R-(N*N-1n)*N/(P-1n)+G-G/(P-1n)+P*G/GP;
 return {byRank:[C0,C1,C2],total:C0+R*C1+G*C2};
}
function replay(deg,poly,s){
 const N=1<<deg;
 function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&N)a^=poly;}return z;}
 function sqr(a){return mul(a,a);}
 const X=Array.from({length:N},(_,i)=>{let x=i;for(let j=0;j<s;j++)x=sqr(x);return x;});
 const M=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>mul(i,j)));
 function rank(C){const B=Array(2*deg).fill(0);let r=0;for(let x of C)while(x){let j=31-Math.clz32(x);if(B[j])x^=B[j];else{B[j]=x;r++;break;}}return r;}
 const out=[0,0,0];
 for(let a=0;a<N;a++)for(let b=0;b<N;b++)for(let c=0;c<N;c++)for(let d=0;d<N;d++)for(let t=0;t<=2;t++){
  const C=[];for(let i=0;i<deg;i++){
   const k=1<<i;
   C.push((M[a][k]^(t>=1?X[k]:0))|(M[c][k]<<deg));
   C.push(M[b][k]|((M[d][k]^(t===2?X[k]:0))<<deg));
  }
  if(rank(C)===2*deg)out[t]++;
 }
 function gcd(a,b){return b?gcd(b,a%b):a;}
 const P=1<<gcd(deg,s),Q=counts(N,P);if(Q.byRank.some((v,i)=>v!==BigInt(out[i])))throw Error("pin count");
 return [N,P,out,String(Q.total)];
}
console.log([replay(2,7,1),replay(3,11,1),replay(3,11,2),replay(4,19,1),replay(4,19,2)]);
```

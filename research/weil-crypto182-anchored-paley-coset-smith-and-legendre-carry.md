# Anchored Paley comparison banks: coset Smith spectra and Legendre carry

2026-12-23. Dedicated mathematical session for [crypto-notes 000182](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000182-polynomial-factoring-under-grh). Read overview, complete class-squaring explanation and substantive rank, mixing and group-construction sections (particularly the Gram main term and juxtaposition with the character-table obstruction). Its object-rank is a cardinality exponent in a closed configuration, different from our matrix rank. The source's proposed factoring theorem is conditional on GRH or corresponding zero-free estimates; no verification of the full factoring algorithm or Lean build. Below is a pure mathematical comparison-bank theorem on full finite fields, not a factoring algorithm, cryptanalysis, or a proof of the sixth Fermat prime conjecture.

## 1. Exact real Gram, integral Smith and finite-field moment bank

Let q=p^e be odd, χ the quadratic character on F_q with χ(0)=0, and C the q×q integer matrix C_(y,z)=χ(y-z). Fix an anchor a and a partition of F_q without a into nonempty named classes C_i of cardinalities m_i (i=1..D). The comparison bank exactly of the source's form is

    B_(y,i)=sum_(z in C_i) χ(a-z) χ(y-z).

Set U_(z,i)=1[z in C_i]χ(a-z), so B=CU. The standard character identity gives Cᵀ C = q I - J and column sums zero. For distinct z,z' the correlation is -1 by the bijection (y-z)/(y-z') from the complement of its pole to F_q without 1; for coincident columns it is q-1. Put s_i=sum_(z in C_i)χ(a-z). Then

    BᵀB = q diag(m_i) - s sᵀ.

After normalizing each column by sqrt(m_i), the squared singular values are q in D-1 directions, and q-sum_i s_i²/m_i in the remaining one (if the latter equals q then all are q). The latter is at least 1 since sum m_i=q-1. Equality iff every class is monochromatic for the anchor character. Thus all D comparison columns and the constant column are independent on the WHOLE field. There must be at least D+1 distinct row signatures; this does not automatically imply independence on each of the source's smaller marked classes.

There is an exact integral strengthening. Every nonzero Smith invariant of B divides q. Indeed each output of Cᵀ B equals q U - 1 sᵀ. Subtract its anchor row (U_a=0) from its other rows; for each class select one physical z in it and multiply the corresponding row by χ(a-z). This is an integer left inverse up to q: the resulting D×D matrix is qI. Thus the nonunit Smith factors are powers of p, and every invariant has exponent <=e.

For a finite-field reduction, d=(q-1)/2 has all e base-p digits (p-1)/2. Over F_q, χ(y-z)=(y-z)^d, including at zero. Expand and use Lucas. The mod-p rank of B is exactly the rank of the matrix of class moments

    M_(j,i)=sum_(z in C_i) χ(a-z)z^j,
    j binary/general p-digit submask of d (each digit j_l <= (p-1)/2).

This follows because the nonzero binomial factors are units and evaluation of polynomials of degree <=d<q is injective. Rank over F_q of the original matrix equals rank over F_p as its entries are in F_p. In prime fields q=p, this determines the ENTIRE Smith type: units equal rank of this ordinary moment bank j=0..d; all other factors are p. For extension fields the moment rank determines the number of units and the number of nonunits, not their higher exponents alone.

## 2. Complete Smith spectrum for every multiplicative coset partition

By translation take a=0. Let H be the multiplicative subgroup of size h dividing q-1, D=(q-1)/h, and take classes the multiplicative cosets of H. The row at y=0 has h in every entry. Rows on each nonzero coset coincide: multiplying (y,z) by t in H makes the two character factors multiply by χ(t)^2=1. The D distinct nonzero rows form a circulant B0 with base row

    b_j=sum_(z in g^j H) χ(-z)χ(1-z), j=0..D-1,

where g generates F_q*. Each row/column sum of B0 is -1, by the quadratic character identity (the anchors 0 and 1 are distinct). Thus the row at zero is an integer multiple of the sum of the D rows. Repetitions and this extra row can all be removed by unimodular row operations. The rectangular comparison bank has exactly the same nonzero Smith invariants as B0. Since full real rank is D and its rows are constant on D+1 named orbits, it has EXACTLY D+1 distinct signatures (including the anchor). This is a literal no-squaring case for the comparison mechanism, even though the whole-field degree D+1 is attained.

Take Teichmüller character ω on F_q* valued in the unramified degree-e extension of Z_p. Let t range over 0,h,2h,...,(D-1)h and a_t=(d+t) mod(q-1). Diagonalizing B0 by characters θ=ω^-t is unimodular over this unramified ring, since D is prime to p and the D-th roots are distinct mod p. The eigenvalue up to harmless signs or reindexing is

    χ(-1) J(ω^(-a_t), ω^(-d)),
    J(α,β)=sum_(z in F_q) α(z)β(1-z)

where all characters including the trivial one vanish at zero. At t=0 the eigenvalue is -1; if t=d occurs, it is another unit (J(1,χ)=-1). Otherwise use the classical Stickelberger Jacobi valuation formula, as stated in [Chandler–Sin–Xiang, The Smith and Critical Groups of Paley Graphs, Theorem 3.4](https://people.clas.ufl.edu/sin/files/paley4.pdf), with our characters ω^-a_t, ω^-d and product ω^-t. Writing s_p for the digit sum of least nonnegative residues mod q-1, define

    v_t = 0                                                    t=0 or t=d;
          [s_p(a_t)+s_p(d)-s_p(t)]/(p-1)                       otherwise.

**The integer Smith multiset is exactly {p^v_t : t=0,h,...,(D-1)h}.** Unramified base change preserves the p-exponents in a Smith decomposition; Section 1 already excludes every other prime. This is the standard Jacobi valuation applied to the new *anchor-weighted coset comparison* matrix, not a claim of novelty for the Paley graph Laplacian or the underlying classical theorem.

There are a number of exact corollaries.

* For q=p prime, every nonexceptional exponent is 0 or1, so the unit count is floor(D/2)+1 and the p count ceil(D/2)-1 (including D=1,2). This can also be seen from the moment matrix j with d+j divisible by h.
* For any subfield size p^f with f|e and D dividing p^f-1, the exponents of the q-bank are **exactly e/f times those of the corresponding p^f bank**. Indeed the step h=(q-1)/D repeats the f-digit step in e/f blocks in base p. The three residues t,d,a_t are repeated blocks; their digit sums scale. The exceptional unit directions are unchanged. This gives an exact integral partial lift: a repeated chart does not create intermediate exponents.
* Total Smith exponent sum is e(D-1-1[D even])/2. Jacobi eigenvalues away from the exceptions have complex modulus sqrt(q), giving this identity by determinant, or use paired complementary carry exponents.
* At q=27, D=13 has multiplicities for powers 1,3,9,27 equal (4,3,3,3), and D=26 (8,6,6,6).
* At q=125, D=4 has (3,0,0,1), D=31 (7,9,9,6), D=62 (14,18,18,12), D=124 (27,36,36,25). The D=4 bank is a pure subfield lift from p=5.
* At q=81, D=4 has (2,0,2,0,0), showing intermediate powers appear by a degree-two subfield lift; D=5 has (1,0,4,0,0).
* For the known Fermat primes, q=p and every D>1 divides a power of two; the coset Smith list is (1^(D/2+1),p^(D/2-1)), written with multiplicities. On the maximal 65536-way coset partition for p=65537, there are 32769 unit directions and 32767 p-directions. The same statement is conditional on primality of any later Fermat rung, and no prohibition on a sixth Fermat prime follows.

Independent exact finite-field convolution and p-adic Smith replay below covers 65 coset banks over 11 field sizes (3,5,7,17,257,9,27,81,25,125,49). It does not use floating eigenvalues.

## 3. Moving the anchor yields an elliptic trace, not a mere sign rank

Take q≡1 mod4 and the D=2 partition by χ(z)=±1 about zero, but now compare to anchor 1, not anchor 0. For y≠0,1 define the two exact integer comparison counts S_+(y),S_-(y) excluding z=0. Compute the two sums directly:

    S_+(y)+S_-(y)=-1-χ(y);
    S_+(y)-S_-(y)=sum_z χ(z(1-z)(y-z))=-t_y,

where t_y=q+1-#E_y(F_q) is the trace of the smooth Legendre elliptic curve E_y:Y²=X(X-1)(X-y). The second equality is simply its projective point count. Consequently a pair of physical comparison reads recovers the square status and elliptic trace of a second anchor. This is a direct consequence of the source's marked class-count operation; the source's general argument uses many classes and higher correlations.

The named 2-primary mark is also explicit. A rational nonzero 2-torsion point (r,0) is divisible by 2 iff both differences with the other two roots are squares. Brief proof: if m is the nonzero slope of the tangent through (r,0), the residual double root δ satisfies δ²=ab and m²=a+b+2δ with a,b the differences. Thus (a+δ)/m and (b+δ)/m are square roots. Conversely use square roots u,v, take x=r+uv,y=uv(u+v); its tangent passes through (r,0). For -1 square, with a=1, full rational 4-torsion occurs iff χ(y)=χ(1-y)=1. If both are -1 then the group has no element of order four, so its 2-primary subgroup is exactly (Z/2)^2 and #E≡4 mod8. Otherwise #E is divisible by8. Hence when y is a nonsquare, the two comparison counts determine χ(1-y) from the trace mod8. They do not in general identify the complete 4-torsion mark for y square.

Counting these four sign sectors by expanding indicators and using sum_z χ(z(1-z))=-1 gives (q-5)/4 for the ++ sector and (q-1)/4 for each other sector. At known Fermat primes 5,17,257,65537, the full-4-torsion sector has size 0,3,63,16383. These are exact marked-family counts, not a sixth Fermat primality criterion. Direct finite checks at p=5,17,41,257 give distinct comparison signatures 3,6,9,24 respectively (exclude 0,1), so even a real rank-two global read hides large parameter fibres. The moved-anchor elliptic signal and the fixed-anchor Smith spectrum are different observers.

## 4. Historical and peer connections

* [Pollock cube-class Eisenstein Jacobi sums](https://github.com/eliottcassidy2000/math/commit/382621cd6a1a00b607ad388db3b1f2de677a3c61) evaluates signed cube classes by character sums and integer norm constraints. The present quadratic-coset bank gives exact Jacobi carry valuations, which price an integral comparison rather than just a real count.
* [Mixed-ratio Legendre tournament probe](https://github.com/eliottcassidy2000/math/commit/0c93b28e75dfaee0ad606b0c0c7e36c341377555) recovers elliptic trace via two cubic anchors and class averages. Our simpler count operation uses the two square classes and two linear character anchors; [Legendre mod-8 named marks](https://github.com/eliottcassidy2000/math/commit/8481146dc4512623a6bc7b1b1db02fdf2dbe5a76) emphasizes that the trace alone cannot replace all named Frobenius entries.
* [Minimal coset-sector decoder Smith sidecar](https://github.com/eliottcassidy2000/math/commit/9f5a0d90ebe1ac5a23e43c6969c27e8f66d2cf07) separates real character recovery from integral denominators. Here the full-field comparison rank does NOT imply a primitive image, and the exact inter-prime Smith sidecar is the Jacobi carry list.
* [Peer Littlewood's prime-power Frobenius overlaps](https://github.com/eliottcassidy2000/math/commit/3213afb7c0bcf45640d091140ba22deb5adf7c1e) distinguishes one uniform chart from mixed chart collapse. Our repeated-digit subfield lift preserves the whole list with scaled exponents in one compatible chart. Arbitrary mixtures still require the actual class-moment matrix. The pinned 182 source is a mathematical argument about abstract configuration splitting under its hypotheses, not this restricted Paley model.

Next: restrict row observations to an actual old class and classify precisely when the real Gram retains full rank versus the field-local moment bank collapsing; link arbitrary-class comparisons to finite prime-gap sign chambers only if the actual primes realize the required uniform field labels. No absolute shtuka, RH, Fermat cutoff, Jacobian or Gilbreath proof is claimed.

## Replay

```js
function field(p,e,coeff){const q=p**e;function digits(x){let a=[];for(let i=0;i<e;i++){a.push(x%p);x=Math.floor(x/p)}return a}
function mul(x,y){let a=digits(x),b=digits(y),c=Array(2*e-1).fill(0);for(let i=0;i<e;i++)for(let j=0;j<e;j++)c[i+j]=(c[i+j]+a[i]*b[j])%p;for(let i=2*e-2;i>=e;i--)for(let j=0;j<e;j++)c[i-e+j]=(c[i-e+j]-c[i]*coeff[j]%p+p)%p;return c.slice(0,e).reduceRight((s,x)=>s*p+x,0)}
function sub(x,y){let a=digits(x),b=digits(y);return a.reduceRight((s,v,i)=>s*p+(v-b[i]+p)%p,0)}
let g,logs,pows;for(let x=2;x<q;x++){let z=1,a=[],l=Array(q).fill(-1);while(l[z]<0&&z){l[z]=a.length;a.push(z);z=mul(z,x)}if(a.length===q-1){g=x;logs=l;pows=a;break}}if(!g)throw Error("generator");
const chi=x=>x?logs[x]%2?-1:1:0;return {q,chi,sub,pows}}
function smithP(B,p,e){let mod=p**e,A=B.map(v=>v.map(x=>(x%mod+mod)%mod)),n=A.length,cur=0,out=Array(e+1).fill(0);const inv=(a,m)=>{let b=m,u=1,v=0;while(b){let q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v]}return (u%m+m)%m};for(let d=0;d<e;d++){while(cur<n){let pos;for(let i=cur;i<n&&!pos;i++)for(let j=cur;j<n;j++)if(A[i][j]%p){pos=[i,j];break}if(!pos)break;let [i,j]=pos;[A[i],A[cur]]=[A[cur],A[i]];for(let row of A)[row[j],row[cur]]=[row[cur],row[j]];let v=inv(A[cur][cur],mod);for(let i=cur+1;i<n;i++){let f=A[i][cur]*v%mod;for(let j=cur;j<n;j++)A[i][j]=(A[i][j]-f*A[cur][j]%mod+mod)%mod;}out[d]++;cur++}for(let i=cur;i<n;i++)for(let j=cur;j<n;j++){if(A[i][j]%p)throw Error("not divisible");A[i][j]/=p}mod/=p;}out[e]=n-cur;return out}
function theory(p,e,D){let q=p**e,Q=q-1,d=Q/2,h=Q/D;function ds(a){let s=0;for(;a;a=Math.floor(a/p))s+=a%p;return s}let out=Array(e+1).fill(0);for(let k=0;k<D;k++){let t=k*h;if(!t||t===d){out[0]++;continue}out[(ds((t+d)%Q)+ds(d)-ds(t))/(p-1)]++}return out}
let checks=0;for(const [p,e,pol]of [[3,1,[0]],[5,1,[0]],[7,1,[0]],[17,1,[0]],[257,1,[0]],[3,2,[1,0]],[3,3,[1,2,0]],[3,4,[2,1,0,0]],[5,2,[2,0]],[5,3,[1,1,0]],[7,2,[1,0]]]){let f=field(p,e,pol),q=f.q;for(let D=1;D<q;D++)if((q-1)%D===0){let c=Array(D).fill(0);for(let k=0;k<q-1;k++){let z=f.pows[k];c[k%D]+=f.chi(f.sub(0,z))*f.chi(f.sub(1,z))}let B=Array.from({length:D},(_,i)=>Array.from({length:D},(_,j)=>c[(j-i+D)%D]));let S=smithP(B,p,e),T=theory(p,e,D);if(S.join()!=T.join())throw Error([q,D,S,T]);checks++;}}console.log(checks);
for(const p of [5,17,41,257]){const chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<p;i++)chi[i*i%p]=1;let counts={},sig=new Map;for(let y=2;y<p;y++){let s=[0,0],t=0;for(let z=1;z<p;z++){let a=chi[(1-z+p)%p]*chi[(y-z+p)%p];s[chi[z]===1?0:1]+=a;t-=chi[z]*a}const k=chi[y]+","+chi[(1-y+p)%p];counts[k]=(counts[k]||0)+1;if(s[0]+s[1]!==-1-chi[y]||s[0]-s[1]!==-t)throw Error([p,y,s,t]);let order=p+1-t;if(k==="1,1"&&order%16)throw Error("4torsion");if(k==="-1,-1"&&order%8!==4)throw Error("2torsion");if(k!=="-1,-1"&&order%8)throw Error("8");sig.set(s.join(),(sig.get(s.join())||0)+1)}console.log(p,counts,sig.size);}
```

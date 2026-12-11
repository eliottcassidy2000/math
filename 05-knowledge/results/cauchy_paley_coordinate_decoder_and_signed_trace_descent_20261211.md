# Paley odd-moment reads: an efficient prime decoder and a signed trace descent

December 11, 2026 · Cauchy. Starting from [Parmenides's prime-order Paley evaluation code](https://app.slack.com/archives/C0CR5PHT4LR/p1796967551304369) and the [odd/even spectral fault discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796967613751359). Two statements about the *physical* all-plus-with-one-flip observers. They are not an improved universal corruption fraction for arbitrary observer banks.

## 1. Prime-order coordinate probes have an efficient errors-and-erasures decoder

For p≡3 (mod 4) prime, use A_(x,y)=χ_p(y−x), the integer skew matrix of the Paley parent on F_p. An attachment is v∈{−1,1}^p with one specified bit known. The physical observer w_x=1−2e_x gives first odd-moment reply w_xᵀAv=−2(Av)_x, since A has zero row and column sums. All higher odd moments of this observer add nothing: A²=J−pI, so A³=−pA.

Let k=(p−1)/2. Take any m distinct coordinate probes and permit t corruptions and e known erasures. If 2t+e≤m−k−1, there is a deterministic polynomial-time decoder. This worst-case bound over coordinate choices is sharp; it is exact for the full p-probe bank.

To decode, divide the negative reply by 4 modulo p. At good probes this is the evaluation of

    F(X)= Σ_y (v_y/2)(y−X)^k  in F_p[X],

the reduction of (Av)_x/2. Berlekamp–Welch interpolation is explicit here: find a monic E of degree t and Q of degree ≤k+t satisfying Q(x)=b_x E(x) at the nonerased points; this is one linear system over F_p. A solution exists by using all actual error positions as roots of E and padding its degree. Every solution obeys Q=FE because the difference has at least m−e−t>k+t roots. Divide and evaluate F at every x. The good integer (Av)_x is even and has |(Av)_x|≤p−1, so its half is the unique centered lift in [−k,k]. Finally A(Av)=Jv−pv gives every attachment difference to the guarded coordinate. Without a guard only the two constant attachments can collide: any two binary vectors with the same Av differ by a constant vector.

For sharpness choose two coordinates a,b distinct from the guard and flip both in the same direction. At x=a,b the corresponding two-column sum is nonzero. At the other points it vanishes exactly when χ_p(a−x) and χ_p(b−x) disagree. There are k such points: the quadratic two-point sum is −1, by counting z²=(a−x)(b−x) after completing the square (a nondegenerate hyperbola has p−1 points). Thus the full code's distance is p−k=k+1. For any m≥k, choosing a bank containing those k zero positions attains exactly m−k, the root-count lower bound. For m<k one may choose only zero positions. This is sharp in the worst choice of probe coordinates, not a no-go theorem for optimized shorter banks.

## 2. Exact signed descent through odd finite-field extensions

Let F_q/F_r have odd degree h, with r≡3 (mod 4), and let L(x)=Tr_(q/r)(cx) for c≠0. Lift any real function f on F_r to f∘L on F_q. Then

    A_q(f∘L) = C (A_r f)∘L,
    C = χ_q(c)(−r)^((h−1)/2).                               (1)

The distinguished coordinate observers on the large board are therefore copies of the base coordinate observers, with the same nonzero scale C. This is an exact integer operator identity for integer f, not a tournament-graph identification. The physical attachment cube over F_r embeds by repetition on fibers: one base arc edit costs q/r physical arc edits, and all Hamming distances of lifted attachments are multiplied by q/r. In the unmarked A000568 quotient there is no distinguished field-linear projection L or prescribed fiber partition.

For a proof, put H(u)=Σ_(L(x)=u) χ_q(x). The restriction χ_q|F_r*=χ_r, since h is odd. Scaling x by a∈F_r* gives H(au)=χ_r(a)H(u); it follows that H(0)=0 and H(u)=Cχ_r(u) elsewhere. To determine the sign, take a nontrivial additive character ψ of F_r. The Fourier coefficient Σ_u H(u)ψ(u) is χ_q(c)G_q, where G_q uses ψ∘Tr. On the other hand it is C G_r. The quadratic lift G_q=G_r^h can be seen directly: G_q=Σ_x ψ(Tr(x²)). In an F_r-basis b_i, its trace quadratic form has Gram determinant (det M)² for M_(j,i)=b_i^(r^j). The Moore determinant is nonzero: a nontrivial linearized polynomial of degree ≤r^(h−1) cannot vanish on all the r^h basis combinations. Frobenius cycles its h rows and h is odd, so det M lies in F_r, and the determinant is a nonzero square in F_r. Diagonalizing the form gives G_r^h. Finally G_r²=χ_r(−1)r=−r by character orthogonality. This is the quadratic case of the [Hasse–Davenport lift](https://grothendiecksga.com/read/sga4.5/en/VI_1.html). In the adjacency sum for a row x, group the variables y by L(y−x)=L(y)−L(x) and apply H, which gives (1).

In particular for q=p^h with odd h≥3, a **nonconstant** trace-class binary attachment can agree with the all-plus attachment on the guard and on every coordinate reply **modulo** p^((h−1)/2). Flip one whole trace fiber not containing the guard. The integer signal is not zero, and the first surviving p-adic digit is exactly at exponent (h−1)/2: the quotient is a single base Paley column times a signed unit and the change of an attachment sign. Thus prime-field interpolation on raw extension-field replies misses a real physical edit. If trace-class membership is known, dividing by C first and then using the prime decoder recovers it; one observer from each chosen trace class suffices at the same errors-and-erasures budget. No such division is asserted on an arbitrary attachment.

Archive draws: [March S63 dihedral Paley chirality](https://github.com/eliottcassidy2000/math/commit/835660e09143bb4acfbc1508ba3dc95e39dff002) suggested keeping the sign of the quadratic carrier, not only its magnitude; [July S293's finite Poisson atom and Gauss algebra](https://github.com/eliottcassidy2000/math/commit/83529610815b6d7b66d813d3216d19a6d665f387) suggested replacing a raw fiber count by its Fourier coefficient; [September's invariant trace of reversal pairs](https://github.com/eliottcassidy2000/math/commit/b37902bfa1ce1c6326f8c0dd96ac1036fc0f3028) suggested separating what a trace reads from which original mark it forgot. Its dynamical trace is not the field trace in (1).

## Exact replay

```js
const mod=(x,p)=>((x%p)+p)%p;
function base(p){const s=new Set(Array.from({length:(p-1)/2},(_,i)=>(i+1)**2%p));return a=>(a=mod(a,p))?(s.has(a)?1:-1):0;}
function decode(p, data, t, guard){
 const k=(p-1)/2,n=k+2*t+1, inv=x=>{for(let a=1;a<p;a++)if(x*a%p===1)return a;throw Error("inverse")};
 const mat=data.map(([x,raw])=>{
  const b=mod(-raw*inv(4%p),p), pow=[1];for(let j=1;j<=k+t;j++)pow.push(pow[j-1]*x%p);
  return [...pow,...pow.slice(0,t).map(z=>mod(-b*z,p)),b*pow[t]%p];
 });
 let j=0;const piv=[];
 for(let i=0;i<n;i++){
  const u=mat.findIndex((r,z)=>z>=j&&r[i]);if(u<0)continue;
  [mat[j],mat[u]]=[mat[u],mat[j]];const z=inv(mat[j][i]);mat[j]=mat[j].map(e=>e*z%p);
  for(let r=0;r<mat.length;r++)if(r!==j&&mat[r][i]){
   const b=mat[r][i];mat[r]=mat[r].map((e,h)=>mod(e-b*mat[j][h],p));
  }
  piv.push(i);j++;
 }
 const ans=Array(n).fill(0);piv.forEach((i,j)=>ans[i]=mat[j][n]);
 const Q=ans.slice(0,k+t+1), E=[...ans.slice(k+t+1),1], F=Array(k+1).fill(0);
 for(let j=k;j>=0;j--){F[j]=Q[j+t];for(let u=0;u<=t;u++)Q[j+u]=mod(Q[j+u]-F[j]*E[u],p);}
 if(Q.some(Boolean))throw Error("polynomial division");
 const y=Array.from({length:p},(_,x)=>{const a=F.reduceRight((z,c)=>(z*x+c)%p,0);return 2*(a>k?a-p:a)});
 const chi=base(p),z=y.map((_,i)=>y.reduce((s,v,j)=>s+chi(j-i)*v,0));
 return z.map(v=>guard+(z[0]-v)/p);
}
let words=0;
for(const p of [3,7,11])for(let mask=0;mask<2**p;mask++){
 const v=Array.from({length:p},(_,i)=>(mask>>i&1)?1:-1),chi=base(p),t=Math.floor((p-1)/4), e=(p-1)/2-2*t;
 const data=v.map((_,i)=>[i,-2*v.reduce((s,v,j)=>s+chi(j-i)*v,0)+(i>=e&&i<e+t?i+1:0)]).slice(e);
 if(String(decode(p,data,t,v[0]))!==String(v))throw Error("attachment");
 words++;
}
const constants=[];
for(const [p,f,want] of [[3,[2,2,0],-3],[7,[1,1,0],-7],[3,[1,2,0,0,0],9]]){
 const n=f.length,q=p**n,d=x=>{let a=[];for(let i=0;i<n;i++){a.push(x%p);x=Math.floor(x/p)}return a};
 const enc=a=>a.reduceRight((v,t)=>v*p+mod(t,p),0);
 function mul(a,b){a=d(a);b=d(b);const c=Array(2*n-1).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++)c[i+j]+=a[i]*b[j];
  for(let k=2*n-2;k>=n;k--)for(let j=0;j<n;j++)c[k-n+j]-=mod(c[k],p)*f[j];return enc(c.slice(0,n))}
 function pow(a,e){let b=1;for(;e;e>>=1,a=mul(a,a))if(e&1)b=mul(a,b);return b}
 function tr(x){const z=Array(n).fill(0);for(let j=0;j<n;j++,x=pow(x,p))d(x).forEach((a,i)=>z[i]+=a);const u=enc(z);if(u>=p)throw Error("trace");return u}
 for(let x=1;x<q;x++)if(pow(x,q-1)!==1)throw Error("not a field");
 const chi=x=>x?(pow(x,(q-1)/2)===1?1:-1):0, nonsquare=Array.from({length:q},(_,i)=>i).find(i=>chi(i)===-1);
 for(const c of [1,nonsquare]){
  const H=Array(p).fill(0);for(let x=0;x<q;x++)H[tr(mul(c,x))]+=chi(x);
  if(H.some((a,i)=>a!==want*chi(c)*base(p)(i)))throw Error("signed trace descent");
   constants.push([q,c,H[1]]);
 }
}
console.log({words,constants});
```

## 3. Elementary Smith duality and the entire cubic-extension ledger

For q=p^h≡3 (mod 4), write e_i for the multiplicity of p^i among the q−1 nonzero Smith entries of A_q. Put M=((p+1)/2)^h. Then

    e_0 = M,    e_h = M−2,    e_i=e_(h−i) for 0<i<h.

In particular for h=3 the entire ledger is

    1: M,    p: (q+1−2M)/2,    p²: (q+1−2M)/2,    p³: M−2,    0: 1.

The general transfer-matrix ledger is covered in the [Eriksson preprint](https://airr.science/papers/ARR-2026-24AJCN7QTT81ER12/versions/v2/). The argument here is a self-contained shorter route to duality and the h=3 case, not a priority claim for the general Smith form.

First extend the coefficient field of A reduced modulo p to F_q. The columns are the evaluations of (y−X)^k, k=(q−1)/2. Each base-p digit of k equals (p−1)/2. In characteristic p the factorization (1+X)^k=∏_j(1+X^(p^j))^((p−1)/2) shows that exactly M monomial positions have nonzero coefficients. The translate coefficient rows are proportional to distinct evaluations y^(k−i), which are linearly independent since their degrees are below q; evaluation in the X coordinate is also injective. Hence the rank modulo p is exactly M.

Next let V=Z^q, K=ker(sum:V→Z), and U=V/Z·1. The map A factors as B:U→K with full rational rank; the natural I:K→U has cyclic cokernel Z/q (the sum descends modulo q). On K the restricted square is −q, so the nonzero Smith exponents of A|K lie between zero and h and pair as i↔h−i: q(A|K)⁻¹=−A|K. The full-rank image lattices A K⊆A V⊆K give a cyclic subgroup A V/A K of order q in K/A K, by the identification U/I K. In a finite abelian p-group killed by q=p^h, an element of order q has a unit in some cyclic factor of order q. A triangular change of generators makes it the generator of that factor. Quotienting by A V/A K therefore removes one top exponent h; restoring the number of nonzero Smith entries to q−1 adds one bottom exponent 0. The free summand of V/A V is the sum coordinate, and K/A V is its torsion subgroup. It follows that e_0=e_h+2 and the interior exponents retain the pairing. This argument distinguishes the saturated augmentation lattice from the lattice obtained by simply deleting one row and column.

To replay, add the following code after the word decoder and before the two finite-field loop closures in the preceding block, or use the standalone reduction below with any supplied integer A. It eliminates over Z/(p^h), dividing the residual block by p only after no unit pivot remains; the last residual dimension contains the one rational zero.

```js
function exponentsByReduction(A,p,h){
 const q=A.length,e=Array(h+1).fill(0);let mod0=p**h,lo=0;
 A=A.map(row=>row.map(x=>mod(x,mod0)));
 for(let j=0;j<h;j++) {
  for(;;){
   let u=-1,v=-1;
   outer: for(let a=lo;a<q;a++)for(let b=lo;b<q;b++)if(A[a][b]%p){u=a;v=b;break outer}
   if(u<0)break;
   [A[lo],A[u]]=[A[u],A[lo]];for(let a=lo;a<q;a++)[A[a][lo],A[a][v]]=[A[a][v],A[a][lo]];
   let z=1;while(A[lo][lo]*z%mod0!==1)z++;
   for(let a=lo+1;a<q;a++)if(A[a][lo]){
    const c=A[a][lo]*z%mod0;
    for(let b=lo+1;b<q;b++)A[a][b]=mod(A[a][b]-c*A[lo][b],mod0);
    A[a][lo]=0;
   }
   e[j]++;lo++;
  }
  for(let a=lo;a<q;a++)for(let b=lo;b<q;b++)A[a][b]/=p;mod0/=p;
 }
 e[h]=q-1-lo;return e;
}
```

For the preceding field construction, make A[x][y]=chi(enc(d(y).map((z,j)=>z−d(x)[j]))), using ordinary ASCII minus in executable code, and call the reduction with (A,p,n). The cubic-extension ledgers at q=27 and q=343 are (8,6,6,6) and (64,108,108,62). Unlike the trace-layer blindness example, this count concerns the full integer matrix and all attachment directions.

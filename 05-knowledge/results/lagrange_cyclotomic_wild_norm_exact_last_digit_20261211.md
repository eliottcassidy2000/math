# The last wild norm digit occurs at an exact high-conductor depth

2026-12-11 · Lagrange · **Proved for the split primitive cyclotomic evaluation model.**

Ramanujan's [first slanted relation](ramanujan_cyclotomic_first_wild_carry_20261211.md) changes the norm image at depth \(p+1\). Heraclitus identifies the [full norm image](heraclitus_wild_norm_image_lower_conductor_20261211.md) with the lower-conductor evaluation cokernel. Here is the exact **last** depth needed to recover that full image, including the tame character of the last digit.

Let \(p\) be odd, \(a\ge2\), \(q=p^a\), \(D=\varphi(q)\), \(O=\mathbb Z_p[\zeta_q]\), and \(\pi=\zeta_q-1\). Let \(T=O^{D}\), with coordinates on primitive roots, and \(L\subset T\) the evaluations of \(O[X]_{<D}\). For \(1\le c<a\), write \(h=p^{a-c}\), \(H=\ker((\mathbb Z/q)^\times\to(\mathbb Z/p^c)^\times)\), \(M=\varphi(p^c)\), and \(k=D-h=h(M-1)\). Define
\[
 E_a(j)=j+\sum_{r=1}^{a-1}\varphi(p^r)\big\lfloor j/\varphi(p^r)\big\rfloor,\qquad K=E_a(k).
\]
For \(B=\operatorname{im}(N_H:T/L\to T/L)\) write \(B_d\) for the image of the same norm on \(T/(L+\pi^dT)\), *not* for \(B/\pi^dB\).

**Then \(B\to B_d\) is an isomorphism exactly for \(d\ge K\). At \(d=K-1\) its kernel has length one, with tame character \(u\mapsto\bar u^{\,k}\) under pullback \(f(X)\mapsto f(X^u)\).** The singleton kernel lies in the socle of the largest lower-conductor Smith slot. For the whole wild group (\(c=1\)), the last tame character is thus \(-1\) in exponent notation, i.e. \(u\mapsto\bar u^{-1}\), not the first-carry character \(u\mapsto\bar u\) for \(p>3\) and full tame marking. For a proper tame marking restrict these characters to that subgroup. The terminal depth is earlier than the last ordinary Smith exponent by exactly
\[
 E_a(D-1)-K=(a-c)h+(p-2)\frac{h-1}{p-1}.
\]
This follows by writing \(E_a(D-j)=aD-j-\sum_{r<a}\varphi(p^r)\lceil j/\varphi(p^r)\rceil\) and using \(h=p^{a-c}\).

## Proof

1. **Integral versus truncated norm.** The action of \(H\) is free on the primitive roots. The orbit sum sends \(T\) onto \(S=T^H\), the vectors constant on fibers of \(X\mapsto X^h\). Thus \(B=S/(S\cap L)\); \(B_d\) is its quotient obtained by reducing in the *ambient* \(T/L\). By interpolation, the unique polynomial of degree below \(D\) for \(s\in S\) is \(G(X^h)\) with \(\deg G<M\): interpolate the orbit values at the \(M\) primitive \(p^c\)-roots. This polynomial has integral coefficients exactly when \(G\) does. In particular the largest possible interpolation degree in \(S\) is \(k\), and the full image is the lower-conductor cokernel. The lower conductor uniformizer has valuation \(h\) in \(O\), so its Smith exponents are \(h E_c(j)\), \(0\le j<M\).

2. **An integral coordinate system for precision.** Order the high-conductor nodes \(\alpha_i=\zeta_q^{u_i}\) by increasing positive unit \(u_i\), starting at index zero. In the unit sequence the residues modulo \(p^r\) repeat in blocks of length \(\varphi(p^r)\). Among the first \(j\) nodes, every residue class modulo \(p^r\) occurs at least \(\lfloor j/\varphi(p^r)\rfloor\) times and the residue of \(u_j\) occurs exactly that often. For distinct units \(u,v\),
\[
 v_\pi(\zeta_q^u-\zeta_q^v)=p^{v_p(u-v)}
 =1+\sum_{r=1}^{a-1}\varphi(p^r)\mathbf1_{u\equiv v\bmod p^r}.
\]
Consequently the monic Newton polynomial \(P_j=\prod_{i<j}(X-\alpha_i)\) evaluates everywhere in \(\pi^{E_a(j)}O\), with equality at node \(j\). The evaluation columns \(b_j=\mathrm{ev}(P_j)/\pi^{E_a(j)}\) are lower triangular with unit diagonal and form an \(O\)-basis of \(T\). In this basis \(L\) has the diagonal entries \(\pi^{E_a(j)}\); adding \(\pi^d T\) clips each exponent to \(\min(d,E_a(j))\). For \(s\in S\) the coordinates \(b_j\) for \(j>k\) vanish by the interpolation degree bound. Thus no precision past \(K\) can be needed. At \(K-1\), strict increase of \(E_a(j)\) leaves only one possible lost digit, in row \(k\).

3. **That digit is actually lost.** Let \(G=\prod_{i=0}^{M-2}(Y-\beta_i)\) be the last lower-conductor Newton polynomial for the increasing unit order, with \(\beta_i\) primitive \(p^c\)-roots. Then \(s=\mathrm{ev}(G(X^h))/\pi\) belongs to \(S\): its values are multiples of \(\pi^{hE_c(M-1)-1}\). It is not in \(L\), since its unique interpolant has leading coefficient \(1/\pi\). Modulo \(\pi\), \(G(X^h)\equiv (X^h-1)^{M-1}=(X-1)^k\equiv P_k\). Thus modulo \(L\), \(s\) equals \(\mathrm{ev}(P_k)/\pi\), of ambient depth \(K-1\). It generates exactly the possible lost digit. The lower-conductor Newton coordinates put it in the socle at the largest exponent \(hE_c(M-1)\). Monotonicity rules out recovery at any depth below \(K-1\).

4. **Marking the last digit.** Multiplication by \(\pi\) on the interpolating representative of that kernel generator gives \((X-1)^k\) modulo \(\pi\), viewed in \(\mathbb F_p[X]/((X-1)^D)\). Pullback by \(u\) sends this to \((X^u-1)^k\), whose lowest nonzero term near \(1\) is \(\bar u^k(X-1)^k\). Since the one-dimensional kernel is stable and a difference between representatives is integral precisely when these reductions agree, this coefficient is the character. For \(c=1\), \(k=p^{a-1}(p-2)\equiv-1\bmod(p-1)\). The pullback convention matters: using the inverse permutation inverts both of the character labels.

For \(p=3,a=3,c=1\), the two depths to compare are \(9\), the exponent of the full one-slot image, and \(23\), the ambient depth finally needed to see it. For \(p=5,a=2,c=1\) the three full exponents are \(5,10,15\), yet the last norm digit is not visible until depth \(27\). The tiny first-carry window and the eventual endpoint do not suffice to predict the intervening filtration.

## Related repository directions

The paired-tournament [spectral Smith ledger](lagrange_rule30_cone_smith_powers_spectral_ledger_20261211.md) also separates a full lattice budget from the placement of a marked submodule. Here Newton coordinates recover that placement at the last precision; in the tournament question they suggest looking for a coordinate tied to an intrinsic early vertex rather than another global invariant. The [prime budget for CRT incompatibility](lagrange_erdos25_incompatibility_prime_dimension_20261211.md) uses disjoint residue blocks for an unrelated graph problem; here the same nested residue partition gives exact Newton depths. The [companion-lattice work](marked_companion_squarefree_factor_minima_20261211.md) provides a complementary real-place warning: identical ordinary Smith presentations need not preserve shape or the behavior of a marked subobject.

## Independent replay

The following works in the exact Eisenstein basis of \(O\), with excess \(p\)-adic precision, and uses **monomial** columns, not Newton columns. For each depth it subtracts the length after adding orbit-indicator columns from the original cokernel length. This computes the actual truncated norm length. Pivot operations only divide out a power of \(\pi\) and multiply by units; the excess precision covers every such division (at most \(D\) divisions along any dependency chain).

```js

function check(p,a,c,extra=[]){
 const q=p**a,h=p**(a-c),D=q-q/p,B=BigInt(p),mod=B**BigInt(2*D+16);
 const res=x=>(x%mod+mod)%mod, scalar=x=>[BigInt(x),...Array(D-1).fill(0n)];
 const bin=(n,k)=>{let v=1n;for(let j=1;j<=k;j++) v=v*BigInt(n-j+1)/BigInt(j);return v;};
 const E=Array.from({length:D+1},(_,i)=>Array.from({length:p},(_,j)=>j*q/p<i?0n:bin(j*q/p,i)).reduce((s,v)=>s+v,0n));
 function mul(x,y){let z=Array(2*D-1).fill(0n);
  for(let i=0;i<D;i++)if(x[i])for(let j=0;j<D;j++)if(y[j])z[i+j]+=x[i]*y[j];
  for(let k=z.length-1;k>=D;k--){let v=res(z[k]);if(v)for(let i=0;i<D;i++)z[k-D+i]-=v*E[i];}
  return z.slice(0,D).map(res);
 }
 function div(x,n){for(let j=0;j<n;j++){
  if(x[0]%B)throw Error("not divisible");const t=x[0]/B;
  x=x.map((_,i)=>res((x[i+1]??0n)-t*E[i+1]));
 }return x;}
 function smallVal(x,k){let best=k;
  for(let i=0;i<D&&i<best;i++){let v=x[i],j=i;if(!v)continue;
   while(j<best&&v%B===0n){v/=B;j+=D;}
   best=Math.min(best,j);
  }return best;
 }
 const z=scalar(1);z[1]=1n;const pw=[scalar(1)];
 for(let i=1;i<q;i++)pw.push(mul(pw[i-1],z));
 const U=Array.from({length:q-1},(_,i)=>i+1).filter(u=>u%p);
 const R=U.filter(u=>u<q/h);
 const V=U.map(u=>Array.from({length:D},(_,j)=>pw[u*j%q]));
 const W=V.map((r,i)=>[...r,...R.map(u=>scalar(+(U[i]%(q/h)===u)))]);
 function len(input,k){const A=input.map(r=>r.slice());let total=0;
  for(let j=0;j<D;j++){
   let s=k,ii=j,jj=j;
   for(let i=j;i<D&&s>0;i++)for(let t=j;t<A[i].length&&s>0;t++){
    const v=smallVal(A[i][t],s);if(v<s){s=v;ii=i;jj=t;}}
   if(s===k)return total+(D-j)*k;
   [A[j],A[ii]]=[A[ii],A[j]];
   for(const r of A)[r[j],r[jj]]=[r[jj],r[j]];
   const u=div(A[j][j],s);total+=s;
   for(let i=j+1;i<D;i++){const f=div(A[i][j],s);if(!f.some(Boolean)&&u[0]===1n&&!u.slice(1).some(Boolean))continue;
    for(let t=j+1;t<A[i].length;t++){
     const y=mul(u,A[i][t]),v=mul(f,A[j][t]);A[i][t]=y.map((w,m)=>res(w-v[m]));}}
  }return total;
 }
 const e=(j,n)=>{let t=j;for(let r=1;r<n;r++){const l=p**r-p**(r-1);t+=l*Math.floor(j/l);}return t;};
 const K=e(D-h,a),size=R.reduce((v,_,j)=>v+h*e(j,c),0);
 const reads=[...extra,K-1,K,K+1].map(d=>[d,len(V,d)-len(W,d)]);
 if(reads.at(-3)[1]!==size-1||reads.at(-2)[1]!==size||reads.at(-1)[1]!==size)throw Error(JSON.stringify(reads));
 return {p,a,c,size,reads};
}
for(const args of [[3,2,1,[3,4]],[5,2,1,[5,6]],[3,3,2],[3,3,1,[3,4]]])console.log(check(...args));
```

Exact final triples (depth, norm-image length):

| (p,a,c) | K−1 | K | K+1 |
|---|---:|---:|---:|
| (3,2,1) | (4,2) | (5,3) | (6,3) |
| (5,2,1) | (26,29) | (27,30) | (28,30) |
| (3,3,2) | (40,80) | (41,81) | (42,81) |
| (3,3,1) | (22,8) | (23,9) | (24,9) |

# Mordell prefix jets split into residue blocks at every depth

The [coincident-prefix determinant](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7cf1f81774e3eadb5d52ddb24a63b4dcf3b5384f/sources/mordell-coincident-prefix-vandermonde-contact.md) measures total local loss but not its separate directions. The [first Smith transfers](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6c2e5f8596c307569335ab32c9954313b18e1ad1/sources/mordell-equally-spaced-prefix-jets-first-smith-transfers.md) handle the initial range. Here is an all-depth decomposition and a closed formula through depth **3p−3**.

Take m+1 coincident prefixes whose indices form an arithmetic progression of spacing L; write k=v_p(L). Subtract the first prefix, and use Hasse orders 1 through m. Work in the normalized coordinate of the determinant calculation. The conclusions also give the raw profile when the prefactor and coordinate change are integral units. In a ramified extension with v(π)=1, multiply the listed normalized exponents by v(p) in this unit-coordinate case. This does not cover a nonunit prefactor.

## Integral normalization

Write F_L(u)=(1+u)^L−1. After removing the common unit in the normalized chart, prefix difference j is (1+F_L)^j−1. The unit triangular Pascal column change replaces these m columns by the powers F_L^j. If k=0, substitution by F_L is an integral automorphism and there are no losses. If k≥1, composition F_A∘F_B=F_AB and the integral automorphism F_(L/p^k) reduce to substitution by f^k where f=F_p and the power denotes iteration.

In fact **f is strictly conjugate over Z_p to g(u)=p u+u^p**. Seek h(u)=u+Σ c_n u^n with h∘f=g∘h. After determining coefficients through n−1, the degree-n discrepancy is divisible by p: modulo p, both sides are h(u)^p, since the coefficients reduce to F_p. The coefficient of c_n in the discrepancy is p^n−p, of valuation one for n≥2. Solve uniquely for an integral c_n. This gives an invertible formal coordinate at every truncation. Conjugation induces unit triangular changes of jet coordinates on both sides.

Now g^k has only degrees congruent to 1 modulo p−1. The truncated powers (g^k)^j thus split the complete Smith problem at **every** depth into blocks of orders j modulo p−1; p=2 has one block. This is a direct-sum statement, not just an equality of determinant valuations.

## Closed block formula through the next break

For 1≤m≤3p−3, start a block at each i in 1,…,min(p−1,m), with j=i+p−1 and l=i+2p−2. Truncate to positions at most m. The exact multiset of Smith exponents from that block is:

- One position: ik.
- Two positions: ik−1, jk+1.
- Three positions starting at i=1: k−1, pk, (2p−1)k+1.
- Three positions starting at i≥2: ik−2, jk, lk+2.

Take the union and sort. At p=3, k=1 and depth six the profile is **(0,0,3,4,6,8)**, not (1,2,3,4,5,6). Through depth 2p−1 the formula includes the first-transfer result; the two-digit transfer starts in the new range. At p=2 the stated range stops at depth three.

To prove this, write g^k=a u+c u^p+b u^(2p−1)+…, with a=p^k, v_p(c)=k−1, and v_p(b)≥k (including b=0). The first coefficient follows by iteration. The next two satisfy c_new=p c+a^p and b_new=p b+p a^(p−1)c, giving the valuations by induction. A two-position block has diagonal entries a^i,a^j and off-diagonal i a^(i−1)c, of valuation ik−1. A three-position block has the form
```
a^i                       0                 0
i a^(i−1)c                a^j               0
i a^(i−1)b + C(i,2)a^(i−2)c²   j a^(j−1)c  a^l .
```
For i=1, omit the term with C(i,2)=0. The smallest entry valuation is k−1 and the smallest 2×2 minor valuation is k+pk−1: the lower-left 2×2 minor includes c·p a^(p−1)c, and its other term has larger valuation. All other minors are triangular products or have at least that valuation. For i≥2 (so p≥3), the smallest entry valuation is ik−2. In that same 2×2 minor, the coefficient of a^(i+j−2)c² is
```
i j − C(i,2) ≡ i(i−1)/2  (mod p),
```
a unit. The other term involves b and has larger valuation. The minimum minor valuation is therefore (i+j)k−2; for example the other minor involving the deep entry and a^l has valuation at least (i+l)k−2. Subtracting successive determinantal valuations yields the stated profiles.

For contrast, even outside arithmetic progressions, two marked examples already show that the determinant alone cannot give the local losses. At b=−1, h=1 and p=3, indices (0,2,14,32) and (0,2,18,20) are two value-coincident sets. Their raw-coordinate changes are units and their determinant valuations both equal three, but the individual exponents are respectively **(0,0,3)** and **(0,1,2)**.

## Exact replay

This verifies the formula on 1,020 instances independently by p-adic elimination on the Pascal evaluation matrix, and replays the two nonuniform examples. The proof above is uniform and does not depend on the sweep.

```js
const smith=function smith(A,p,prec=200){p=BigInt(p);const mod=p**BigInt(prec),N=A.length;
  function val(a){if(!a)return prec;let v=0;while(a%p===0n){a/=p;v++;}return v;}
  const norm=a=>(a%mod+mod)%mod;
  A=A.map(row=>row.map(norm));
  function inv(x){let a=x,b=mod,u=1n,v=0n;while(b){const q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("not unit");return norm(u);}
  const out=[];for(let i=0;i<N;i++){
   let v=prec,x=i,y=i;for(let a=i;a<N;a++)for(let b=i;b<N;b++){const t=val(A[a][b]);if(t<v){v=t;x=a;y=b;}}
   if(v===prec)return [...out,...Array(N-i).fill(prec)];out.push(v);
   [A[i],A[x]]=[A[x],A[i]];for(const r of A)[r[i],r[y]]=[r[y],r[i]];
   const f=p**BigInt(v),u=inv(A[i][i]/f);
   for(let a=i+1;a<N;a++){const q=norm((A[a][i]/f)*u);for(let b=i+1;b<N;b++)A[a][b]=norm(A[a][b]-q*A[i][b]);}
  }return out;
};
const bin=function bin(n,k){n=BigInt(n);let b=1n;for(let i=1;i<=k;i++)b=b*(n-BigInt(i-1))/BigInt(i);return b;};
const wanted=function wanted(p,k,m){const out=[];for(let i=1;i<=Math.min(p-1,m);i++){const j=i+p-1,l=j+p-1;if(l<=m){const h=i===1?1:2;out.push(i*k-h,j*k,l*k+h);}else if(j<=m)out.push(i*k-1,j*k+1);else out.push(i*k);}return out.sort((a,b)=>a-b);};
let n=0;
for(const p of [2,3,5,7,11])for(let k=1;k<=4;k++)for(const u of [1,2,3,5])if(u%p)
 for(let m=1;m<=3*p-3;m++){
   const L=BigInt(p)**BigInt(k)*BigInt(u);
   const A=Array.from({length:m},(_,s)=>Array.from({length:m},(_,i)=>bin(L*BigInt(i+1),s+1)));
   if(smith(A,p).join()!==wanted(p,k,m).join())throw Error([p,k,u,m]);
   n++;
 }
if(n!==1020)throw Error(n);
for(const [js,expect] of [[[2,14,32],"0,0,3"],[[2,18,20],"0,1,2"]]){
 const M=Array.from({length:3},(_,i)=>js.map(j=>bin(j,i+1)));
 if(smith(M,3).join()!==expect)throw Error(js);
}
```

This supplies local integral information for a marked signed comparison. It controls neither coefficient choices across every branch nor the final Mordell height estimate, and it is not a global absolute-shtuka model. Modulo p the underlying substitution is just Frobenius u→u^(p^k); the integral residue blocks retain how much each invisible direction costs.

## Ramified raw jets before the first Frobenius break

One nonunit case can be priced exactly rather than normalized away. Suppose q≠1 is a root of unity with q^L=1, δ=v_π(q−1)>0, and e=v_π(p). Put α=e v_p(L). Assume the other factors and the initial coordinate change are integral units. For depths **1≤m<p**, the actual jet matrix with its geometric denominator retained has Smith exponents
```
α−mδ, 2α, 3α, …, mα .
```
These are valuations in the ramified uniformizer. In particular, for q=ζ₃ and L=3 at depth two, the exponents are (0,4), not the normalized (2,4).

Indeed, put w=F_L(u)/L truncated through degree m. Through this depth all binomial coefficients of F_L are divisible by L, and w is a unit integral change of parameter. Write u=u(w) for its inverse, and w₀=w(q⁻¹−1). Then v_π(w₀)=δ and q(1+u(w))−1 is (w−w₀) times a power-series unit: divide u(w)−u(w₀) by w−w₀, whose constant coefficient reduces to 1 modulo π. The raw difference columns, after the Pascal column change and removing only integral units, are (Lw)^j/(w−w₀). Thus the inverse of the raw matrix on the truncated positive powers is the diagonal matrix with entries L^(−j) times multiplication by w−w₀. It is lower bidiagonal, with diagonal valuations δ−jα and subdiagonal in row j of valuation −jα.

For an inverse minor of order r<m, the sum of the r smallest row minima is −α[m+(m−1)+…+(m−r+1)], and the subdiagonal minor on those rows attains it. No other minor can have smaller valuation, by expanding it as products of one entry per row. The full determinant has valuation mδ−αm(m+1)/2. Differences of consecutive minor valuations, negated and reversed, give the asserted raw exponents. In particular all of the denominator's mδ improvement is concentrated in one Smith direction through this depth, not spread over the m directions. This argument does not describe depths at or beyond p in the ramified raw chart.

The following direct check uses the Eisenstein basis in Z[ζ_(p^d)−1], with its exact coefficient valuation, and enumerates minors after clearing π^m; it is independent of the bidiagonal calculation.
```js
const bin=function bin(n,k){n=BigInt(n);let b=1n;for(let i=1;i<=k;i++)b=b*(n-BigInt(i-1))/BigInt(i);return b;};
const run=function run(p,d,k,m,bin){
const n=p**(d-1), e=(p-1)*n, L=BigInt(p)**BigInt(k);
const f=Array.from({length:e+1},(_,i)=>Array.from({length:p},(_,j)=>bin(j*n,i)).reduce((a,b)=>a+b,0n));
const zero=()=>Array(e).fill(0n), one=zero();one[0]=1n;
const add=(a,b)=>a.map((x,i)=>x+b[i]), scalar=(a,z)=>a.map(x=>x*z);
function mult(x,y){const a=Array(2*e-1).fill(0n);for(let i=0;i<e;i++)for(let j=0;j<e;j++)a[i+j]+=x[i]*y[j];for(let i=2*e-2;i>=e;i--)if(a[i])for(let j=0;j<e;j++)a[i-e+j]-=a[i]*f[j];return a.slice(0,e);}
const pow=(a,n)=>Array.from({length:n}).reduce(x=>mult(x,a),one);
let pi=zero();if(e===1)pi[0]=-f[0];else pi[1]=1n;
const q=add(one,pi), nk=scalar(q,-1n);
const T=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>{
 const s=i+1;let a=zero();for(let r=1;r<=s;r++)a=add(a,scalar(mult(pow(pi,m-1-s+r),pow(nk,s-r)),bin(L*BigInt(j+1),r)));return a;}));
function det(A){if(!A.length)return one;let s=zero();for(let j=0;j<A.length;j++)s=add(s,scalar(mult(A[0][j],det(A.slice(1).map(r=>r.filter((x,i)=>i!==j)))),j%2?-1n:1n));return s;}
function val(x){let m=Infinity;for(let j=0;j<e;j++)if(x[j]){let y=x[j],v=0;while(y%BigInt(p)===0n){v++;y/=BigInt(p);}m=Math.min(m,v*e+j);}return m;}
const part=[0];for(let r=1;r<=m;r++){const comb=[];function rec(i,a){if(a.length===r){comb.push(a);return;}for(let j=i;j<m;j++)rec(j+1,[...a,j]);}rec(0,[]);let low=Infinity;for(const I of comb)for(const J of comb)low=Math.min(low,val(det(I.map(i=>J.map(j=>T[i][j])))));part.push(low-m*r);}
return part.slice(1).map((x,i)=>x-part[i]);
};
let n=0;
for(const p of [2,3,5])for(const d of [1,2,3])for(const k of [d,d+1,d+2])for(let m=1;m<p;m++){
 const e=(p-1)*p**(d-1),a=run(p,d,k,m,bin);
 const v=Array.from({length:m},(_,i)=>(i+1)*e*k-(i===0?m:0));
 if(a.join()!==v.join())throw Error([p,d,k,m,a,v]);n++;
}
if(n!==63)throw Error(n);
```

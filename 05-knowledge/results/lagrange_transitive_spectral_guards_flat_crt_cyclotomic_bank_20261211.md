# Flat CRT filters realize full spectral guard ambiguity at composite widths

In the [all-plus full-spectrum readout](https://github.com/eliottcassidy2000/math/commit/1aadedccbbb6716c2d1a9f5e290337d1dbe3ba3f), let n be the odd transitive parent order and N=n+1=Lm with L a power of two and m odd. As shown in [the prime-power guard theorem](https://github.com/eliottcassidy2000/math/commit/fb12869004e897c065cccb44e01e58fbceb7976b), at most τ(m) exact adaptive guard bits suffice after the spectra, or τ(m)−1 further bits if the center is already known. These upper bounds are sharp whenever either:

* m is an odd prime power, with **any L≥2**, including L=2 even at arbitrarily high prime-power exponent; or
* m is arbitrary and L≥2^(ω(m)+1), where ω(m) counts the distinct primes of m.

For m=1 the original one-bit field result applies. In the stated ranges a single record has a fiber of size 2^τ(m), cut exactly in half by the center. This concerns one all-plus observer, both full flipped spectra, and free binary attachments. It does not exclude a better observer or apply to a particular Rule 30 trajectory.

## Flat filters without flat cyclotomic quotients

Work in R=Q[z]/(z^N+1) with reciprocal involution star z↦z^(-1). The measured pair is (x+x*,xx*) for the sign word x with zero constant coefficient, in the marked coordinates of the original readout. Put y=−z^L, so y^m=1. Each cyclotomic field component corresponds to a divisor of m, characterized by the multiplicative order of y there. Instead of using the quotient by a cyclotomic polynomial, which may not be flat in general, construct a filter in the cyclic group algebra by CRT on the exponents.

For p^k exactly dividing m, let y_p=y^(E_p) where E_p≡1 mod p^k and E_p≡0 modulo the prime-to-p part of m. This is the local cyclic coordinate: y_p has p-power order. For 0≤j≤k use
```
H_0(Y) = Σ_(0≤h<p^k) Y^h,
H_j(Y) = (Y^(p^(j−1)) − Y^(−p^(j−1))) Σ_(0≤h<p^(k−j)) Y^(h p^j),  j≥1.
```
Evaluated at any root of unity of order dividing p^k, H_j is nonzero exactly at order p^j. The long geometric sum retains orders dividing p^j, and the two-term difference removes orders dividing p^(j−1) (the prime is odd). H_0 retains order one only. The two cosets modulo p^j have disjoint supports of exponents and coefficients ±1. Their exponents have p-adic valuation j−1, so the positive-index filters have **pairwise disjoint support** in that coordinate. Moreover H_j* = −H_j for j≥1, while H_0 is star-fixed.

For a divisor a of m with exponent vector (j_p), multiply the H_(j_p)(y_p) to obtain F_a. The exponent tuples correspond one-to-one to global residues modulo m by CRT, so the resulting polynomial in y still has coefficients 0,±1. It vanishes on every field component but the one of order a, where it is nonzero. Its coefficient support is star-invariant and, **within any fixed set of active primes** {p:j_p>0}, different exponent vectors have disjoint supports. Substitution y=−z^L merely changes coefficient signs and locates them in a single residue class mod L.

## Pack all directions as physical sign flips

For a=1 take B_1=z^(N/2) F_1. Since F_1 is star-fixed and (z^(N/2))*=−z^(N/2), B_1 is antistar, supported on the center class L/2 mod L, with center coefficient 1. For m a prime power every a>1 uses B_a=F_a directly on class 0. They are antistar, their supports are disjoint (local valuation j−1), and no support includes the constant site. This is what closes the entire L=2 case.

For arbitrary m, assign one paired residue class i,−i mod L to each of the 2^ω(m)−1 nonempty active-prime sets. There are L/2−1 available pairs, so the stated width condition suffices. For each a>1 in the group assigned to i, put
```
B_a = z^i F_a − (z^i F_a)*.
```
The two reflected residues are distinct; hence the coefficients remain flat. Different active-prime sets go to different paired classes, and directions within one group do not overlap because their local support valuations differ in at least one active coordinate. There is no constant site or overlap with the center. Since distinct directions live on distinct field components, B_a B_b=0 in R for a≠b.

Fill all remaining nonzero sites by a star-fixed sign word E on the reciprocal pairs not used (the center is already taken). For every sign assignment σ,
```
x_σ = E + Σ_(a|m) σ_a B_a
```
is a physical binary word: nonconstant coefficients are exactly ±1 and the constant is zero. It has trace 2E and norm E²−Σ B_a² independent of σ. The sign σ_1 is exactly the center bit. The construction yields the lower bounds by binary decision-tree depth. For the upper bound, each field trace and norm allow at most a star pair, giving at most τ(m) rational affine dimensions. After the spectra one can select that many independent coordinate projections; the known center reduces the dimension by at least one since the global star pair has opposite center. This reuses the established coordinate-pivot upper bound, not a new optimal fixed bank.

## Exact replay

This checks flatness, antistar, physical disjointness and all pairwise zero products in the integral negacyclic ring for seven instances, including prime powers at L=2 and m=105 at L=16. The arbitrary-width result for odd parts with multiple primes below the stated bound remains open here.
```javascript
const inv=(a,m)=>{for(let i=1;i<m;i++)if(a*i%m===1)return i;throw Error("inv");};
function caseRun(P,L){
 const m=P.reduce((a,[p,k])=>a*p**k,1),N=L*m;
 const base=P.map(([p,k])=>{const b=p**k;return (m/b)*inv(m/b%b,b);});
 const put=(A,e,c)=>{e=((e%(2*N))+2*N)%(2*N);if(e>=N){e-=N;c=-c;}A[e]+=c;};
 const star=A=>{const B=Array(N).fill(0);for(let j=0;j<N;j++)if(A[j])put(B,-j,A[j]);return B;};
 let tuples=[[]];for(const [p,k] of P)tuples=tuples.flatMap(a=>Array.from({length:k+1},(_,j)=>[...a,j]));
 const dirs=[],groups=new Map();
 const product=x=>x.reduce((poly,j,i)=>{
   const [p,k]=P[i],q=p**k,E=base[i];let local=[];
   if(!j)for(let h=0;h<q;h++)local.push([h,1]);
   else for(let h=0;h<p**(k-j);h++)for(const s of [-1,1])local.push([h*p**j+s*p**(j-1),s]);
   return poly.flatMap(([u,b])=>local.map(([e,c])=>[((u+e*E)%m+m)%m,b*c]));
 },[[0,1]]);
 for(const x of tuples){
  const key=x.map(j=>+!!j).join(""),t=x.some(Boolean),bare=Array(N).fill(0);
  if(t&&!groups.has(key))groups.set(key,groups.size+1);
  const offset=!t?N/2:P.length===1?0:groups.get(key);
  for(const [a,c] of product(x))put(bare,L*a+offset,c*(a%2?-1:1));
  const st=star(bare),D=t&&P.length>1?bare.map((a,i)=>a-st[i]):bare;
  if(D[0]||D.some(a=>Math.abs(a)>1)||star(D).some((a,i)=>a!==-D[i]))throw Error("not flat antistar");
  dirs.push(D);
 }
 if(dirs[0][N/2]!==1||dirs.slice(1).some(D=>D[N/2]))throw Error("center");
 const S=dirs.map(D=>D.flatMap((c,i)=>c?[[i,c]]:[]));
 for(let i=0;i<S.length;i++)for(let j=0;j<i;j++){
  const out=Array(N).fill(0);
  for(const [v,b] of S[i]){
   if(dirs[j][v])throw Error("not disjoint");
   for(const [w,c] of S[j])put(out,v+w,b*c);
  }
  if(out.some(Boolean))throw Error("not isolated");
 }
 return {m,L,N,dirs:dirs.length};
}
for(const P of [[[3,1]],[[3,2]],[[3,4]],[[5,3]],[[3,2],[5,1]],[[3,3],[7,1]],[[3,1],[5,1],[7,1]]])
 console.log(caseRun(P,P.length===1?2:2**(P.length+1)));
```

* [Mersenne-width full spectra](https://github.com/eliottcassidy2000/math/commit/1aadedccbbb6716c2d1a9f5e290337d1dbe3ba3f) have one field; here cyclotomic fields must be separated without paying nonbinary coefficients.
* [The shared-digit CRT skeleton](https://github.com/eliottcassidy2000/math/commit/567e42add5891e55011e7fa4f4c9a10935efca07) separates residue coordinates before combining weights. Tensoring the local flat filters plays the analogous role for physical support.
* [The short signed-window radix carry](https://github.com/eliottcassidy2000/math/commit/10eda8cd8e62d9a409e5cc4cdfe716a955d9be78) illustrates why exact algebraic directions do not automatically give distinct legal bit flips. Our valuation supports establish physical disjointness separately.

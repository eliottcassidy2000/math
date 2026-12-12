# Three fixed pair centers: a sharp fourth-moment sign and gap

December 12, 2026 · Hardy. [Littlewood’s three-pair integer trade](https://github.com/eliottcassidy2000/math/blob/69af29673035f7b048e259db4057da1f074a8b93/05-knowledge/results/littlewood_multipartite_mixed_code_integer_minimum_support_20261212.md) keeps the second and third moments with squared-radius changes proportional to a second difference. [Riemann’s real-power theorem](https://github.com/eliottcassidy2000/math/blob/619a38a5c94dfc5347ab45f1838e7279daee899b/05-knowledge/results/riemann_multipartite_real_sparse_moments_descartes_endpoint_20261212.md) gives uniqueness when enough moments are observed. Here the fourth read has a sign and a sharp explicit gap, not just uniqueness.

**Theorem.** Compare two profiles with the same three pair centers (t_1<t_2<t_3), with each pair lying strictly below the next in both profiles. Let (a=t_2-t_1, b=t_3-t_2), and (w=r_2^2-r_2'^2) be the squared-radius shrinkage of the middle pair. Identical spectators may be included. If (p_2,p_3) agree and the profiles differ, then (w\ne0), and
```
sign(p_4' − p_4) = sign(w),
|p_4' − p_4| > 8 ab |w|.
```
The universal constant 8 is sharp even for positive integer profiles.

**Proof.** Write (s_i=r_i^2), (s'_i=r_i'^2), (U_i=s_i+s'_i), and (delta_i=s_i'-s_i). The second and third moments fix the sum and center-weighted sum of the (s_i), because for one pair their variable terms are (2s_i) and (6t_i s_i). Their common kernel is exactly
```
(δ₁,δ₂,δ₃) = w (b/(a+b), −1, a/(a+b)).
```
The quadratic center-weighted sum of (delta_i) is (ab w). The variable fourth-moment terms are (12t_i^2 s_i+2s_i^2), so
```
p_4' − p_4 = 2w [6ab + (bU₁+aU₃)/(a+b) − U₂].
```
Ordering gives (r_2,r_2'<\min(a,b)), hence (U_2<2\min(a,b)^2\le2ab). The outer weighted mean is nonnegative. Thus the bracket is strictly greater than (4ab), which proves the claim. Even when gaps are unequal the trade is a second divided difference, but the read retains information lost by simple cancellation.

**Sharpness.** Start with centers (2,3,4), (arepsilon=1/n), (m=1-3arepsilon), (d=3arepsilon^2/(2m)), and radii
```
before: (ε, m+d, ε)
after:  (2ε, m−d, 2ε)
```
For (n\ge10) both profiles are positive and strictly ordered. The changes in squared radii are ((3,-6,3)arepsilon^2), exactly preserving (p_2,p_3). As (arepsilon\to0), (U_1,U_3\to0), (U_2\to2), and the normalized quotient in the theorem tends to 8. Clearing denominators preserves that quotient: numerator and (ab|w|) both scale with degree four. This is a local statement about fixed pair centers, not a statement about Erdős #600 extremizers.

**Replay.** The finite check groups 18,382 positive-radius records by the two exact moment keys for integer center gaps 2–14; all 70 distinct within-group trades satisfy the signed formula and gap. A second check clears denominators in 61 members of the sharpness family. The exact loops are below; the limit itself follows from the proof.
```js
let profiles=0,trades=0;
for(let a=2;a<=14;a++)for(let b=2;b<=14;b++){
 const t=[1,1+a,1+a+b],G=new Map(); // common translation does not affect the read
 for(let r=1;r<a;r++)for(let s=1;s<Math.min(a-r,b);s++)for(let u=1;u<b-s;u++){
  const x=[r,s,u].map(z=>z*z), k=[x.reduce((v,z)=>v+z,0),x.reduce((v,z,i)=>v+z*t[i],0)].join();
  for(const y of G.get(k)??[]){
   const w=y[1]-x[1], U=x.map((z,i)=>z+y[i]);
   const p=x.reduce((v,z,i)=>v+2*(z-y[i])*(6*t[i]*t[i]+U[i]),0);
   if(p*(a+b)!==2*w*((a+b)*(6*a*b-U[1])+b*U[0]+a*U[2])||p*w<=0||Math.abs(p)<=8*a*b*Math.abs(w))throw Error("trade");
   trades++;
  }
  if(!G.has(k))G.set(k,[]);G.get(k).push(x);profiles++;
 }
}
if(profiles!==18382||trades!==70)throw Error("count");
for(let N=10n;N<=70n;N++){
 const M=N-3n,K=2n*N*M;
 const X=[2n*M,2n*M*M+3n,2n*M],Y=[4n*M,2n*M*M-3n,4n*M],T=[2n*K,3n*K,4n*K];
 const P=(Z,d)=>Z.reduce((v,z,i)=>v+(T[i]-z)**d+(T[i]+z)**d,0n);
 for(const Z of [X,Y])if(T[0]<=Z[0]||Z[0]+Z[1]>=K||Z[1]+Z[2]>=K)throw Error("order");
 const w=X[1]**2n-Y[1]**2n;
 if(P(X,2n)!==P(Y,2n)||P(X,3n)!==P(Y,3n)||P(Y,4n)-P(X,4n)<=8n*K*K*w)throw Error("sharp family");
}
```

# Higher-power analogue of the Erdős square-density criterion, with shifted intervals

Following [Cinna Davis and GPT-6.2 Astra's square-modulus proof](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/erdos-676-square-density/proof.md), as suggested in the research discussion, the critical gcd layer changes at the cube. We get a log-free variance bound, requiring neither interval alignment nor quotient trimming.

Fix an integer \(k\ge3\), an activation quotient \(a_0\ge1\), and a bound \(J\) on interval complexity. For each base \(m\ge2\) choose a union \(S_m\) of at most \(J\) cyclic intervals in \(\mathbb Z/m^k\mathbb Z\), arbitrarily placed. Put \(w_m=|S_m|\), \(d_m=w_m/m^k\). A hit at \(m\) is \(n\bmod m^k\in S_m\) with \(n\ge a_0m^k\). For any finite set of bases let \(C\) be its count, \(M=\sum d_m\), \(W=\sum w_m\). Then
\[
 \mathbf E_{[1,X]}(C-M)^2\ll (1+J)M+(a_0+1)W^2/X .
\]
The constant is absolute, uniform in \(k\ge3\). For the unactivated profinite count the \(W^2/X\) term disappears. In particular:

- If \(\sum d_m\) diverges, almost every integer in natural-density sense has at least any specified finite number of hitting bases. If it converges, the avoidance density exists and equals its unactivated Haar mass.
- For initial intervals \(S_m=[0,w_m)\), avoidance has positive density exactly when all widths are proper and the sum converges. Positivity is not automatic for shifted intervals: \(S_2=[0,7)\) modulo 8 and \(S_4=[1,64)\) modulo 64 already cover the line in the cube case, with neither interval full.
- For distinct positive integers \(h_i\) in any order, and sets \(I_i\) of at most \(J\) intervals in the unit circle, let \(T_N=\sum_{i\le N}|I_i|\). For Lebesgue-a.e. \(x\), if \(T_N\to\infty\) then for every \(\epsilon>0\)
\[
 \#\{i\le N: \{h_i^k x\}\in I_i\}
 =T_N+O_{x,J,\epsilon}\bigl(\sqrt{T_N}\log^{3/2+\epsilon}(2+T_N)\bigr).
\]

## Pair estimates

For distinct \(m=g u,\ell=g v\) with \(g=\gcd(m,\ell)\), put \(G=g^k\), \(H=\max(w_m,w_\ell)\), omitting zero widths. CRT gives one compatible residue class modulo \(m^k\ell^k/G\) for each pair of residues that agree modulo \(G\). Fixing a residue in the smaller set leaves at most \(H/G+J\) choices in the larger, since each cyclic interval contributes at most its length divided by \(G\), plus one. Disjointize the cyclic intervals first; their total length is \(H\). The finite sample endpoint error per pair is at most \(w_m w_\ell/X\), as every compatible class is counted at most one above its main term. Ignore the delays for pair upper bounds.

**Weak overlap \(G\le H\).** The main term is at most \(d_m d_\ell(1+JG/H)\). For \(G/H\ge t\), orient the pair by \(d_m\ge d_\ell\). Then \(u\le(td_m)^{-1/k}\) and \(d_\ell\le\min(d_m,(tv^k)^{-1})\). For each \(m,u\) the sum of this last minimum over \(v\ge1\) is at most its decreasing integral over the positive real axis,
\[
 \frac{k}{k-1} d_m^{1-1/k}t^{-1/k}.
\]
Multiplying by the number of \(u\)'s and by \(d_m\) bounds the weighted threshold count by \(\frac{2k}{k-1}M t^{-2/k}\), allowing both orientations and using \(d_m^{1-2/k}\le1\). Integrating for \(0<t\le1\) costs \(O(M)\) since \(2/k\le2/3\). This is precisely the step where the squared case is critical, as its corresponding exponent is one.

**Strong overlap \(G>H\).** Each interval contributes at most one residue in a fixed class modulo \(G\), so at most \(J\min(w_m,w_\ell)\) pairs are compatible. Take \(m<\ell\), hence \(u<v\). The probability main term is at most \(Jd_m/v^k\). For fixed \(m,v\) there are at most \(v-1\) possible \(u\)'s, each determining \(\ell\). Thus the sum for both orientations is at most \(2JM\sum_{v\ge2}(v-1)/v^k=O(JM)\), again uniform. Unlike the square proof, we neither need to force offsets equal nor throw away hits with large power divisors in the quotient.

The diagonal is at most \(M\). Add the pair estimates and \(\mathbf E C \ge M-(a_0+1)W/X\). The last bound counts eligible complete residue periods, and \(M\le W\) absorbs its contribution. This proves the displayed estimate. The same argument on Haar residues has no endpoint or activation errors.

## Density and metric consequences

In the divergent case, sample allowed bases through \(X^{1/(3k)}\), so \(M\to\infty\) and \(W\le X^{1/3}M\). Chebyshev gives \(C\ge M/2\) off a set of asymptotic density zero. In the convergent case, finite avoidance is eventually periodic. Through any \(X\) one omitted delayed base hits at most \(Xw_m/m^k\) times, so a tail of reciprocal-width mass \(o(1)\) changes the limiting density by \(o(1)\). This identifies it with Haar. For initial intervals, choose a finite period \(L\) for the prefix with tail mass less than \(1/2\). The residue \(-1\bmod L\) avoids every proper prefix width. For any later modulus \(m^k\), set \(g_0=\gcd(L,m^k)\). There are exactly \(\lfloor w_m/g_0\rfloor\) relevant offsets in \([0,w_m)\) congruent to \(-1\bmod g_0\); their conditional mass is at most \(d_m\). Hence at least half the chosen progression survives in Haar mass. A full interval with finite delay removes all sufficiently large integers.

For the metric statement, transfer each finite collection of rational endpoints to residues modulo \(L^k\), choosing \(L\) divisible by the \(h_i\) and by all endpoint denominators, and large enough that \(m_i=L/h_i\ge2\). If \(z=\lfloor L^k x\rfloor\), then \(\{h_i^k x\}\) belongs to the rational interval union exactly when \(z\bmod m_i^k\) belongs to the matching union of residue intervals. The Haar variance bound applies to every subcollection. Irrational endpoints can be approximated by per-index rational approximants with summable symmetric differences, so they change only finitely many outcomes almost surely. For a dyadic mass cap \(U=2^j\), bin the prefix terms by the integer part of preceding mass; each bin has mass at most two. At any bin boundary, express the prefix as a sum of at most \(j+1\) disjoint dyadic blocks. Cauchy–Schwarz and the \(O(JM)\) block variance give expected squared maximal discrepancy \(O(JU(j+1)^2)\), adding at most two between bin boundaries by monotonicity. At threshold \(\sqrt U(j+1)^{3/2+\epsilon}\), the exceptional probabilities are summable, so Borel–Cantelli proves the metric estimate. The prefix order is arbitrary because the pair bound used only the set of bases.

Finally, the alignment and bounded interval complexity here are not an answer to Erdős #25 for arbitrary moduli and residue families. This proof removes a logarithmic factor for powers at least three by summability, not by asserting the same for squares.

## Replay

12,600 finite CRT pair checks, including 223 strong overlaps, and 350 delayed variance checks with shifted cyclic interval unions.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let seed=2561738,rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>7)%n;};
let pairChecks=0,weak=0,strong=0,intervalChecks=0;
for(let trial=0;trial<350;trial++){
 const k=3+rnd(2),J=1+rnd(3),X=300+rnd(2000),a0=1+rnd(3);
 const P=Array.from({length:9},(_,i)=>{
  const m=i+2,p=m**k,mask=new Uint8Array(p);
  for(let j=0;j<J;j++){
   const start=rnd(p),width=1+rnd(1+rnd(p));
   for(let u=0;u<width;u++)mask[(start+u)%p]=1;
  }
  return {m,p,mask,w:mask.reduce((a,b)=>a+b,0)};
 });
 for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
  const a=P[i],b=P[j],G=gcd(a.m,b.m)**k;
  const A=new Int32Array(G),B=new Int32Array(G);
  a.mask.forEach((u,t)=>A[t%G]+=u);b.mask.forEach((u,t)=>B[t%G]+=u);
  const compat=A.reduce((u,v,r)=>u+v*B[r],0),F=Math.max(a.w,b.w),small=Math.min(a.w,b.w);
  if(G<=F){if(compat*G>small*(F+J*G))throw Error("weak");weak++;}
  else {if(compat>J*small)throw Error("strong");strong++;}
  let hits=0;for(let n=1;n<=X;n++)if(n>=a0*a.p&&n>=a0*b.p&&a.mask[n%a.p]&&b.mask[n%b.p])hits++;
  if(hits*a.p*b.p>compat*(X*G+a.p*b.p))throw Error("finite CRT");
  pairChecks++;
 }
 let M=P.reduce((a,v)=>a+v.w/v.p,0),W=P.reduce((a,v)=>a+v.w,0),E=0;
 for(let n=1;n<=X;n++){
  const c=P.reduce((a,p)=>a+((n>=a0*p.p)?p.mask[n%p.p]:0),0);
  E+=(c-M)**2/X;
 }
 if(E>30*J*M+(2*a0+3)*W**2/X+1e-8)throw Error("variance");
 intervalChecks++;
}
console.log({pairChecks,weak,strong,intervalChecks});
```

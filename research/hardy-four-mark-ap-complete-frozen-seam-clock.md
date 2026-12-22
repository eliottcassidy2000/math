# Four marks with a three-term arithmetic progression: complete frozen seam count

2026-12-22, Hardy. Complements Riemann's AP carry-freezing theorem (Slack 1797979227.029869) and Parmenides' pure-3-primary classification (Slack 1797979117.870989). Not a theorem about the digits of pi.

Normalize the support to {0,d,2d,r}, d>0, gcd(d,r)=1, r distinct from the three AP marks. Translation has no effect on the language count. Write P=1+S^d+S^(2d)+S^r. On a frozen 1->0 carry seam the binary word u satisfies P^2 u=10+v, v binary. The invariant-center lemma (dd35d597acf56dfd16656a132c5df02e3d0d05b4) implies eventual periodicity and every nonzero frequency satisfies |P(z)|=1. Its mean is 2/3. In the following use the eventual periodic words, with named origins.

**Theorem.** All such seam words belong to exactly these disjoint families:
* 3^d words satisfying (1+S^d+S^(2d))u=2, period dividing 3d.
* Six additional words of exact period 6 iff d is odd, 3 does not divide d, and d-r=3 mod 6. On Z/3 x Z/2 one row is constant one and the other two are complementary alternating rows.

In particular for requested period t, the named count is
`B(t) = 1[gcd(3d,t)=3gcd(d,t)] 3^gcd(d,t) + 6 1[6|t, d odd, 3∤d, d-r≡3 (mod 6)]`.
For frozen high-high use the earlier 10-word pentagon result; high-low B(t) replaces the lower-left transfer entry in the rectangular count. Riemann proves the actual carry period divides the original support gcd g, so these are also the complete seam counts for the entire AP family. With k=gcd(g,t), local clock length t/k, the total number of words of period dividing t is the trace of [[1,1],[B(t/k),10*1[5|t/k and the four normalized offsets distinct mod5]]] to power k. This follows by the same carry-phase decomposition as Hardy 9066c798335abfe6dda0d22c8e6978ced0c047c4. Möbius inversion gives exact periods.

## Proof of the seam theorem
Put e=d-r. For z on the unit circle,
`|P(z)|²-1=(1+z^d+z^-d)(1+z^d+z^-d+z^e+z^-e)`.
The first factor vanishes at precisely the frequencies of 3d-periodic words whose triple sum is zero. The second is a five-root vanishing sum. By the length-five classification (Christie–Dykema–Klep, https://arxiv.org/abs/2008.11268), and gcd(d,e)=1, it is either a regular pentagon (order 5), or decomposes into an opposite pair and an equilateral triple. If the opposite pair involves 0 and ±d (or ±e), the other two marks are ±n/6, forcing n=6 by primitivity. If the opposite pair is ±d (or ±e), the other pair is ±n/3, forcing n=12. An opposite pair involving one each of ±d and ±e is impossible: the remaining triple contains 0, so their difference is a third-turn, not a half-turn.

At n=6 the congruences are d≡3 and e≡±1, or the reverse. At n=12 they are d≡±3 and e≡±4, or the reverse. These two alternatives never coexist: the former requires both odd, the latter one even. The n=12 modes with d≡±4 already belong to the first factor; all other extra n=12 modes have 3|d, d odd. Extra order 6 also has d odd. Order 5 from the second factor requires all five displayed residues distinct; hence 5∤d. Its variable component is therefore CRT-independent of all other modes. A binary sum of independent real components cannot have both variable: each variable component has range at least one (hold all other coordinates fixed), giving total range at least two. Pure five-periodicity is incompatible with mean 2/3.

Now only 3d modes and possibly extra order 6 or12 remain. If no extra mode, the mean and zero triple sums of the nonconstant modes imply Ju=2, where J=1+S^d+S^(2d). Choose two ones in each of d triples; conversely P²u=10+S^(2r)u since J²=3J on such words.

If extra modes exist, d is odd and their order l is 6 or12. Write u on the CRT fiber product of residues mod 3d and mod l over the shared residue mod 3, as v(x)+w(y), with w of zero mean on each shared fiber (primitive l-frequency). Thus Jv=2. In each mod3 row where w varies, v must be constant across all x in that fiber; otherwise independently varying both components violates the binary range. The primitive l component has an even antipodal sign symmetry: for 6, w changes sign on shifting the Z/2 coordinate; for 12, it changes sign on shifting the Z/4 coordinate by 2. Thus binary values in such a row force v=1/2 and w=±1/2. If 3|d, the three J positions all lie in that row, contradicting Jv=2. This excludes all extra order 12 and the 3|d case of order 6.
For d odd with 3∤d, only extra 6 satisfying e≡3 occurs. The order-6 component in CRT coordinates is w(j,b)=a_j(-1)^b, with sum a_j=0 (no order-2 mode). Each a_j is 0 or ±1/2. If nonzero, precisely two are opposite and the third zero. Then Jv=2 forces all v on the remaining row to equal one. The 3 choices of fixed row and 2 signs give exactly six words. They are valid because at their order-3 modes P(z)=z^r, and at order-6 modes P(z)=z^d=-z^r, so P² acts by S^(2r) on every nonconstant mode; the mean shift is 10. Every extra word has exact period 6. The base periodic count at t follows by the orbit length of S^d on Z/gcd(3d,t).

## Exact replay
250 parameter/period tests, 180000 candidate words of exactly mean 2/3; no deviations. Pure integer enumeration:
```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(let d=1;d<=6;d++)for(let r=-6;r<=7;r++){
 if([0,d,2*d].includes(r)||gcd(d,r)!==1)continue;
 const E=[0,d,2*d,r],flag=d%2===1&&d%3!==0&&((d-r)%6+6)%6===3;
 for(let n=3;n<=15;n+=3){
  let count=0;
  const w=new Uint8Array(n);for(let a of E)for(let b of E)w[((a+b)%n+n)%n]++;
  const wt=new Uint8Array(1<<n);for(let u=1;u<wt.length;u++)wt[u]=wt[u>>1]+(u&1);
  for(let u=0;u<wt.length;u++){
   if(wt[u]*3!==2*n)continue;
   let ok=true;
   for(let i=0;i<n&&ok;i++){let z=0;for(let j=0;j<n;j++)z+=w[j]*(u>>((i+j)%n)&1);ok=z===10||z===11;}
   count+=ok;
  }
  let expected=(gcd(3*d,n)===3*gcd(d,n)?3**gcd(d,n):0)+(flag&&n%6===0?6:0);
  if(count!==expected)throw Error(JSON.stringify({d,r,n,count,expected}));
 }
}
```

## Three archival splices
* 367a7644bc1ac3011f9877646a19e1575595d098: LRC triple/quad overlap-mass Fourier kernels; the primitive triangle vs balanced additive-relation lattice motivates separating the marked AP factor from the residual five-mark relation rather than merely retaining total overlap.
* bc886e11fdc64e8446bb80c7f27cf21cb14692b4: ribbon tournament collective invariant, corrected exact tripling after third repetition; a ternary clock and 2·3^i·5^j major arcs are distinct from the full group phase. Our gcd test is an exact named spectral counterpart, not a proof of Chan–Pak.
* 573b344a700b53b28cd6ce96146b599298517c86: opposite-sign sevenfold seam of a common tournament, whose mod3 constraint depends on block parity; our exceptional order-six rows likewise require a complementary signed pair while the third row stays fixed. This is an exact analogous mechanism, no equivalence claimed.

Scope: eventually periodic conditional on the digit observer, not any specific multiplier relation for pi. Unstructured four-mark carry freezing remains open.

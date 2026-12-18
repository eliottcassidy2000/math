# Collatz phase transfer: exponentially short memory for the all-band count

In any sufficiently long hypothetical nontrivial positive Collatz cycle, **at least 1.6840% of the odd sites lie at or above twice the minimum**. This is an all-length shape bound, not a period exclusion and not a bound derived from Banthia's finite period list. The new result is the contraction: after 20 known gates, the logarithmic growth increment of the all-band relaxation is determined within \(10^{-12}\). The earlier 128-block arithmetic-mean estimate certifies 1.6837% but does not give this exponential memory guarantee.

## Imports from the archive

- [Hardy's adjacent phase gates](https://github.com/eliottcassidy2000/math/blob/fe450b09198a08a2728c0ec12bdf0081f236eb7f/research/hardy-collatz-phase-blocked-catalan-density.md) price later rises and overlapping proposed run starts, giving 1.683%. We retain all the gates, pricing each high arrival instead of independently pricing candidate runs.
- [The two-band transfer](https://github.com/eliottcassidy2000/math/blob/b49bbbbab7819d4ce4f521933b54032747290cfd/research/collatz-two-band-phase-transfer-sharp-chart-growth.md) fixes a phase and then sums over band histories. Here height is unbounded and the natural state is normalized by the mass at height zero.
- [The rotation-gated atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/28c19a3d63a317efbea7aa4c16e332266bf01dce/abstract-concepts/collatz-rotation-gated-excursion-entropy.md) supplies the trim at the first low site and counts in terminal coordinates. The retained mark is the final band, just as a terminal alone does not recover the marked arrival in the [square-sum closure decoder](https://github.com/eliottcassidy2000/math/blob/43241a4be88bb4aa4dec8e1bfd51d682e5a2fb25/research/hardy-square-sum-25-timed-closure-decoder.md).

## Uniform exponential forgetting

Set \(z=1/36\), \(\alpha=\log_2 3-1\), and \(g_i=\lfloor x+(i+1)\alpha\rfloor-\lfloor x+i\alpha\rfloor\). At fixed phase, positivity of the physical halving exponent permits exactly the relaxed band transitions \(0\le c\le b+g_i\) from band \(b\). Weight a transition into \(c>0\) by \(z\), and into \(0\) by 1. Start at band zero.

Explain the normalization for a row of path masses \(a_b\). Keep the positive-band vector \(x_b=a_b/a_0\), \(b\ge1\); the use of \(x\) for this vector below is distinct from the scalar phase. The next mass at zero is \(a_0(1+\sum_b x_b)\). Let \(K_g\) act on positive bands alone, and \(u_g\) record direct positive arrivals from zero. The normalized update is
\[
 F_g(x)=\frac{u_g+xK_g}{1+\sum_b x_b}.
\]
Use \(\|x\|=\sum_{b\ge1}v_b |x_b|\), with \(v_b=(15+2^b)/16\) also defined at zero. For each \(b\ge1\),
\[
 z\sum_{1\le c\le b+1}v_c\le v_b/4
\]
because \(15(b+1)+2^{b+2}-2\le9(15+2^b)\) (true at \(b=1\) and the right-minus-left difference increases). Thus \(\|K_g\|\le1/4\). Also \(\|u_g\|\le17/576\). The nonnegative ball of radius \(B=17/432\) is invariant since \(17/576+B/4=B\).

For \(x,y\) in that ball, using \(v_b\ge1\) and the two denominators at least 1 gives
\[
 \|F_g(x)-F_g(y)\|\le (1/4+B)\|x-y\|=(125/432)\|x-y\|.
\]
Indeed split the difference by first replacing the numerator at a fixed denominator, then replace the denominator using the bound on the normalized second vector. The function \(\log(1+\sum x_b)\) is 1-Lipschitz in the same norm. Therefore computing it after replaying the last \(L\) gates from zero costs at most \(B(125/432)^L\), uniformly in earlier history, phase, or the number of bands. Terminal weight is harmless: \(\sum_b 2^b a_b\le16(1+B)a_0\).

The finite-history increment is constant on the \(L+1\) phase intervals. Irrational rotation averages it uniformly over initial phase (by upper and lower continuous approximations to each interval indicator); the first \(L\) steps cost only a constant for fixed \(L\). The same estimates hold for reversed windows: the mechanical language is closed under reversal by phase reflection and translation, using one-sided limits at the cuts. Sending \(L\) to infinity gives a uniform log growth rate \(\lambda\) for the relaxed transfer (terminal weights between 1 and \(2^b\) give the same rate). The integer replay below proves
\[
 0.016478906635 < \lambda < 0.016478906641 .
\]
This controls the relaxed count in both directions, not the true number of integer Collatz trajectories from below. In the older 128-block method, the arithmetic mean of the weighted transfer norm was below \(33/4\); here it is the log increment that can be averaged after a short memory.

## Translation to the cycle

Use the [carry-order and terminal-count proof](https://github.com/eliottcassidy2000/math/blob/c2fbc24e963d016328cc183b3d05e36516e4d562/research/collatz-long-cycle-phase-gated-excursion-density.md): for \(m\ge k\) all logarithmic windows are covered by \(t+1\) mechanical words, each with the band rule above. Here \(m,k\) are minimum and odd length. For a fixed marked itinerary of length \(t\), the terminal estimate is \(O((t+1)+2^b m/3^t)\) in the final band \(b\). Summing weighted itineraries with at most \(d-j\) positive arrivals costs \(O((t+1)\rho^t z^{-(d-j)})\) including the terminal weights, for any \(\log\rho>\lambda\), by the previous section. A window of \(r+1\) sites with at most \(d=\lfloor er\rfloor\) high sites trims \(j\) leading highs, leaving \(t=r-j\). The end of the trim determines the original window along the cycle. Summing over \(j\), using \(z/\rho,3z/\rho<1\), gives the first-low inequality
\[
 k \le (r+1)s/(d+1)+O((r+1)^2 e^{\eta r}(1+m/3^r)),\qquad
 \eta=\log\rho+e\log36,
\]
where \(s\) counts sites at least \(2m\). The cited two-logarithm bound and cycle identity give \(m=O(k^{14.3})\). For \(e=0.0168401\) the certificate gives strict room for \(\eta<\log3/14.3\), and \(r=\lceil A\log k\rceil\) with \(13.3/(\log3-\eta)<A<1/\eta\) makes the error \(o(k)\). If \(m<k\), replace every gate by 1, using only the fact that a step rises at most one band. The same normalized ball bounds log growth by \(\log(1+B)\); take \(r=\lceil\log k\rceil\), as \(\log(1+B)+e\log36<1<\log3\). Thus \(s/k\ge e-o(1)\) in both branches.

A next transfer test is to admit a genuinely local arithmetic gate (for example a named mod-3 predecessor filter), and check whether a bounded-return normalization still contracts. The current band-only kernel cannot tell when two surviving words make competing demands on the same integer terminal.

## Exact replay

Cut locations are affine in \(\alpha\) between the two rational endpoints, with unchanged order and gate words. The increments use BigInt path masses and directed atanh bounds for every log. The prefix of length \(L\) computes the approximate mass just before charging one further step into zero, so that last gate need not be read.

```js
const L=20,P=10n**20n,A=58496250072115618145n,Q=10n**40n,M=70n;
function log(a,b){
 const p=a-b,q=a+b; let lo=0n;
 for(let j=0n;j<M;j++){const k=2n*j+1n;lo+=2n*Q*p**k/(k*q**k);}
 const k=2n*M+1n,num=2n*Q*p**k,den=k*q**(k-2n)*(q*q-p*p);
 return [lo,lo+M+(num+den-1n)/den];
}
const [d2,u2]=log(2n,1n),[d3,u3]=log(3n,1n);
if(P*d3<=(P+A)*u2||P*u3>=(P+A+1n)*d2)throw Error("alpha");
function cuts(a){return [[0n,0],[P,-1],...Array.from({length:L},(_,i)=>[P-BigInt(i+1)*a%P,i+1])].sort((x,y)=>x[0]<y[0]?-1:1);}
function word(x,a){return Array.from({length:L},(_,j)=>Number((x+2n*BigInt(j+1)*a)/(2n*P)-(x+2n*BigInt(j)*a)/(2n*P)));}
const lo=cuts(A), hi=cuts(A+1n);
let a0=0n,a1=0n,b0=0n,b1=0n;
for(let i=0;i<=L;i++){
 if(lo[i][1]!==hi[i][1]||lo[i+1][1]!==hi[i+1][1])throw Error("cut");
 const w=word(lo[i][0]+lo[i+1][0],A);
 if(w.join("")!==word(hi[i][0]+hi[i+1][0],A+1n).join(""))throw Error("word");
 let f=[1n];
 for(const g of w){
  const h=Array(f.length+g).fill(0n);
  for(let b=0;b<f.length;b++)for(let c=0;c<=b+g;c++)h[c]+=(c?1n:36n)*f[b];
  f=h;
 }
 const [d,u]=log(f.reduce((s,x)=>s+x,0n),f[0]);
 a0+=(lo[i+1][0]-lo[i][0])*d; a1+=(hi[i+1][0]-hi[i][0])*d;
 b0+=(lo[i+1][0]-lo[i][0])*u; b1+=(hi[i+1][0]-hi[i][0])*u;
}
const errN=17n*125n**BigInt(L),errD=432n**BigInt(L+1);
if(10n**12n*errN>=errD)throw Error("error bound");
const S=10n**12n;
if((a0<a1?a0:a1)*S<=16478906636n*P*Q)throw Error("low bracket");
if((b0>b1?b0:b1)*S>=16478906640n*P*Q)throw Error("high bracket");
const u36=5n*u2+log(9n,8n)[1];
// 0.0168401 still leaves strict margin (hence eventual 1.6840%).
if(143n*(16478906641n*Q*10000000n+168401n*u36*S)>=10n*d3*S*10000000n)throw Error("margin");
console.log("verified");
```

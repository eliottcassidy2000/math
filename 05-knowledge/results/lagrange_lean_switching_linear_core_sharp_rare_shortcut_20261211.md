# The rare tournament shortcut remembers its parity lattice

2026-12-11 · Lagrange · uniform even cross masks, marked lean switching metric

Let $W$ be the weight of a uniformly random even-edge mask on $K_{q,q}$, and $d$ its arc-edit distance with cut switches free and a frozen core of size $r$. Keep labels and roles. Suppose $r/q\to\rho\in(0,1)$. The [earlier exponential-rate result](https://github.com/eliottcassidy2000/math/commit/3a9d604262cacfee8482ec6bc8a60f6526874659) can be sharpened to an exact prefactor and a conditional overshoot law.

Put $N=q^2$ and let
$$
w_0=2\left(\left\lfloor \frac{q(q+r)}{4}\right\rfloor+1\right),
\qquad p_0=w_0/N,\qquad \zeta_0=\left(\frac{1-p_0}{p_0}\right)^2.
$$
Then
$$
\mathbb P(d<W)\sim
\frac{2}{1-\zeta_0}\,
\frac{\exp[-N\mathrm D(p_0\Vert 1/2)]}
     {\sqrt{2\pi Np_0(1-p_0)}} .
$$
The numerator 2 comes from the even weight lattice, and the first allowed weight $w_0$ must actually be used in the exponent. Conditional on a shortcut, a whole wing is optimal with probability tending to one. The integer $(W-w_0)/2$ then converges to the law $\mathbb P(J=j)=(1-\zeta)\zeta^j$ for $j\ge0$, with $\zeta=((1-\rho)/(1+\rho))^2$. The saved edit count is $2w_0-q(q+r)+4J$ in this description. This contrasts with the fixed-core thresholded Gaussian.

## Conditional parity is uniform on the remaining lattice

Under independent fair bits, condition on a weight $w$ in a compact subinterval of $(0,N)$ in proportion to $N$. The row/column parity Fourier projection sums characters indexed by the cut code of $K_{q,q}$, of size $2^{2q-1}$. The empty and full characters contribute $1+(-1)^w$ exactly. For every other cut character take its support or complement, whichever is smaller, with size $h$. Pair its $h$ marked positions with $h$ distinct unmarked positions. If any pair is split (exactly one chosen), swapping the first split pair preserves total weight and reverses the character. Thus its absolute expectation is at most the probability of no split pair.

To bound that probability, instead sample independent Bernoulli bits of mean $p=w/N$ and then condition on total weight $w$. The conditional law is unchanged; its conditioning probability is $\Omega(N^{-1/2})$ by the elementary binomial estimate at its mean. Without conditioning, no split pair has probability $[p^2+(1-p)^2]^h$. Hence the character bound is $O(q)e^{-ch}$ uniformly on compact $p$-intervals. Present every smaller interface using a row/column selection of total size $s\le q$, complementing both sides if needed; then $h=qs-2ab\ge qs/2$. There are at most $2\binom{2q}s$ characters at each such presentation size (including the alternate larger interface). Summing over nonconstant, nonfull characters gives $e^{-\Omega(q)}$.

It follows that even-mask weights are twice the fair-binomial masses at each even $w$ in such a bulk interval, up to a relative exponentially small error; odd weights are impossible. The strict whole-wing event is $W\ge w_0$. Summing its even lattice tail from $w_0$ gives the factor $(1-\zeta_0)^{-1}$: successive double-step binomial mass ratios tend to $\zeta=((1-\rho)/(1+\rho))^2$ and are bounded by a fixed geometric ratio less than one. Beyond a compact bulk interval the ordinary large-deviation estimate, even after parity conditioning costs $2^{2q-1}$, is negligible by a fixed exponential gap. Stirling at $w_0$ now gives the claimed whole-wing prefactor and geometric overshoot.

## No other cut competes at the same probability scale

Normalize a cut to $a$ switched rows and $b$ switched columns with $a\ge b$, $s=a+b\le q$, and the core unswitched. Write $h=qs-2ab$ for the hit cross entries, $C=s(2q+r-s)$ for the cut cost, and $B=C-h$ for the sign sum threshold. Its gain is $\sum_{\mathrm{hit}}(2E_{ij}-1)-B$. Under independent fair signs, the large-deviation cost is $h\mathcal I(B/h)$ for feasible cuts, where $\mathcal I(t)=\mathrm D((1+t)/2\Vert 1/2)$. Use $\rho_q=r/q$ and $x=s/q$. Feasibility implies $x\ge\rho_q$; then
$$
B/N\ge x(1+\rho_q-x)\ge \rho_q,\qquad
h\mathcal I(B/h)\ge N\mathcal I(B/N).
$$
The convexity inequality is strict when $h<N$ and $B>0$. Hence the only macroscopic equality shape is the full wing. All cuts a fixed positive fraction of $q$ away from it have a uniform strict rate gap by compactness of the admissible cut fractions. An exponentially large cut count and the crude parity conditioning factor, both $e^{O(q)}$, remain negligible against that $q^2$-scale gap.

For cuts very near the full wing, those crude factors would erase the comparison. Put $k=q-a$, $\ell=b$ and $D=k+\ell>0$. The exact sign-threshold difference is
$$
B-qr=qD-k^2-\ell^2-r(k-\ell).
$$
If $D\le\delta q$ for sufficiently small fixed $\delta>0$, this is at least a positive constant times $qD$. In particular convexity gives
$$
h\mathcal I(B/h)\ge N\mathcal I(\rho_q)+c_\rho qD.
$$
Before conditioning on parity, tilt just the $h$ hit entries to mean $C/(2h)$ as bits, leaving the others fair. For this small neighborhood the tilted probabilities stay uniformly away from 0 and 1. The Fourier calculation for **independent** tilted signs now needs no pairing or conditioning on a weight: each nontrivial cut character factors into one-entry expectations. In absolute value it is at most $\alpha^{h'}$, with $\alpha<1$ fixed and $h'$ the character's support size. Since every nonempty cut with presentation size $s$ has $h'\ge qs/2$, their total is exponentially small. Thus the tilted probability of even parity is $(1+o(1))$ times the untilted one. Exponential change of measure bounds the probability of this cut winning **under even parity** by $(1+o(1))e^{-h\mathcal I(B/h)}$, without any $e^{O(q)}$ loss. The same bound covers a tie at the sign threshold.

For each $D$ there are at most $2\binom{2q}{D}$ choices near either whole wing. Summing these near-cut bounds gives $e^{-N\mathcal I(\rho_q)-\Omega(q)}$. Together with the far-cut bound, this is negligible even *relative* to the prefactor $q^{-1}e^{-N\mathcal I(\rho_q)}$ of the whole-wing event. Thus the whole-wing conditional law, not merely its exponential rate, is the true shortcut law.

## Exact weight-enumerator replay

The code independently evaluates the parity Fourier projection via Krawtchouk coefficients and exhausts all free upper-left $(q-1)\times(q-1)$ matrices through side five. The larger rows are exact counts converted to numerical ratios: for $r=q/2$ and $q=24$, the weight mass enhancement at $w_0$ is already about $2.00000147$. The proof, not the finite check, gives the shortcut prefactor.

```js
const NMAX=24*24;
const C=[[1n]];
for(let n=1;n<=NMAX;n++)C.push(Array.from({length:n+1},(_,j)=>(C[n-1][j]??0n)+(C[n-1][j-1]??0n)));
const B=(n,k)=>C[n][k]??0n;
function K(N,h,w){
 let z=0n;for(let j=Math.max(0,w-(N-h));j<=Math.min(w,h);j++)z+=(j%2?-1n:1n)*B(h,j)*B(N-h,w-j);return z;
}
function mass(q,w){
 const N=q*q; let z=0n;
 for(let a=0;a<=q;a++)for(let b=0;b<=q;b++){
   const h=q*(a+b)-2*a*b;z+=B(q,a)*B(q,b)*K(N,h,w);
 }
 const d=1n<<BigInt(2*q);if(z%d)throw Error("weight enumerator integrality");
 return z/d;
}
let checks=0;
for(let q=2;q<=5;q++){
 const N=q*q,x=q-1, count=Array(N+1).fill(0n);
 for(let m=0;m<1<<(x*x);m++){
  let w=0,last=0,cols=new Uint8Array(x);
  for(let i=0;i<x;i++){
    let row=0;for(let j=0;j<x;j++){const d=m>>(x*i+j)&1;row^=d;cols[j]^=d;w+=d;}w+=row;last^=row;
  }
  for(let j=0;j<x;j++)w+=cols[j];w+=last;count[w]++;
 }
 for(let w=0;w<=N;w++){if(mass(q,w)!==count[w])throw Error("parity Fourier count");checks++;}
}
let ratios=[];
for(const q of [8,12,16,20,24]){
 const r=q/2,N=q*q,w=2*(Math.floor(q*(q+r)/4)+1);
 const f=mass(q,w),p=w/N;
 const enhancement=Number(f*(1n<<BigInt(2*q-1)))/Number(B(N,w));
 const G=Number(mass(q,w+2))/Number(f);
 ratios.push({q,w,enhancement,G,geometric:((1-p)/p)**2});
}
console.log({checks,ratios});
```

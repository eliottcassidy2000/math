# Sparse affine exceptions to terminal-chart rigidity, without assuming Gilbreath

The finite [last-forced-fold computation](https://github.com/eliottcassidy2000/math/blob/9d96e606aaf9c55e39055873448d6d59d4a4027b/research/weil_gilbreath_last_forced_fold_apex_ceiling_and_interval_fibers_20261214.md) can use a fixed small chart modulus through its checked range. The following all-depth result instead selects the precision from the *already known prefix* and pays for its exceptional times by total prime span. It does not prove that modulus 8 suffices, or that any recovered exact wall height equals one.

## Adaptive precision and a three-residue certificate

Index the full prime gaps by g_n=p_(n+1)−p_n, p_0=2. Write
```
D_(n,t) = the rightmost height at row t of the triangle on g_0,…,g_n,
          0≤t≤n,
S_n = Σ_(t=0)^n D_(n,t),       W_n=D_(n,n),
G_(n−1) = max(g_0,…,g_(n−1)).
```
For the terminal launch g_n the fixed drivers are D_(n−1,0),…,D_(n−1,n−1), and the successive arrival heights are D_(n,0),…,D_(n,n). All drivers are bounded by G_(n−1), since absolute differences of nonnegative entries never exceed their largest parent. Choose a power-of-two H>2G_(n−1), using only the prefix.

If the true arrival ever folds with strictly negative comparison, the corresponding positive height after the fold is at most G_(n−1). The pair of observed residues immediately before and after this fold forces the negative sign for any replacement preserving them: otherwise the two output residues would be opposites, which cannot coincide strictly between 0 and H/2. Every later folded height of the replacement is at most G_(n−1), with no bound assumed on the replacement launch. Its final observed residue then fixes the exact apex. In particular **one marked negative comparison, two adjacent right-edge residues, and the apex residue suffice**; this is a certificate for supplied data, not a way to find the comparison without observations.

The only exceptional times are the fully forward launches, equivalently g_n≥S_(n−1), since subtracting all the drivers never changes orientation precisely when this inequality holds. Equality does not occur in the prime-2 setting: every interior right-edge height is even and W_(n−1) odd, while the new gap is even. At an exceptional time the terminal chart agrees along an unbounded arithmetic progression of replacements, with all folds forward and apex z−S_(n−1). For binary H the actual endpoint prime is odd, so Dirichlet even gives unbounded replacements by larger primes in its residue class. This deliberately omits the immediate-next-prime constraint.

## The exceptional launches are sparse, from span alone

For each j≥1, absolute subtraction gives the coordinatewise inequality
```
D_(j−1,t) ≤ D_(j,t)+D_(j,t+1)       (0≤t≤j−1).
```
Thus S_j≥(S_(j−1)+g_j+W_j)/2, in particular the right-edge mass can fall by at most a factor two per launch. On an exceptional launch n all its arrival heights decrease to the positive odd W_n, hence every one of its n even heights is at least 2. It follows that S_n≥2n+1. If the next exceptional launch is n+d then its actual full gap must exceed
```
(2n+1) 2^(1−d).
```

More generally take a band of T consecutive gap indices all at least L, with total actual span M. If it has J≥2 exceptional times, their J−1 spacings have sum ≤T. Summing the previous gap lower bound for their later endpoints and using convexity of 2^(−d) gives the deterministic inequality
```
M ≥ 2(2L+1)(J−1) · 2^(−T/(J−1)).
```
No prime gap theorem is needed for this inequality; parity at the anchor and actual total span suffice. In particular in [N,2N] the prime number theorem gives M=O(N log N). For any fixed A>2, only O(N/(log N)^(A−1)) consecutive exceptional pairs can be spaced by less than log₂N−A log₂log N: such a pair would cost at least a constant times (log N)^A in its later gap. All remaining spacings sum to at most N. Consequently the number of exceptional times in [N,2N] is at most (1+o(1))N/log₂N. The adaptive residue certificate is therefore exact at density one in these bands, without assuming the desired gap cap or classifying the true apex.

For a pointwise spacing, the [Baker–Harman–Pintz theorem](https://doi.org/10.1112/plms/83.3.532) gives g_n≪p_n^0.525; in a dyadic rank band it forces consecutive exceptional times to be at least (1−0.525−o(1))log₂N apart. Under a Cramér-scale gap cap this would sharpen pointwise to log₂N−O(loglog N), and the certificate's H would require only O(loglog p_n) bits. These are conditional improvements on the size of a supplied residue observer. They are not a proof of Cramér-scale gaps, uniform parity/divisibility runs, or unit height at any insufficiently specified index.

The useful distinction from the [fixed-precision skipped-prime countermodel](https://github.com/eliottcassidy2000/math/blob/275d26871d3d27200aefab6ab1228c07d3db4a0d/research/gilbreath_infinite_anchored_countermodel_fixed_lower_chart_20261214.md) is that the preceding prefix is literally consecutive and retained at each observation, not replaced with a separate synthetic history.

## Replay through depth 8,192

The exceptional times in this range are exactly 1 and 3 (right-edge masses 3 and 9). At the other 8,190 depths a three-residue certificate exists at the chosen prior-gap precision. Each mass inequality is also checked against the exact consecutive-prime triangle. The theoretical density bound does not rely on this finite frequency.

```js
const N=8192,S=new Uint8Array(100000),P=[];
for(let p=2;P.length<N+2;p++)if(!S[p]){P.push(p);if(p*p<S.length)for(let q=p*p;q<S.length;q+=p)S[q]=1;}
let old=[1],A=[],sum=1,G=1,cert=0;
for(let n=1;n<=N;n++){
 const gap=P[n+1]-P[n],D=[gap],H=2**Math.ceil(Math.log2(2*G+1));let at=-1;
 for(let t=0;t<n;t++){const z=D[t]-old[t];if(z<0)at=t;D.push(Math.abs(z));}
 const M=D.reduce((a,b)=>a+b,0);
 if(2*M<sum+gap+D.at(-1))throw Error("mass");
 if((gap>=sum)!==(at<0))throw Error("affine");
 if(at<0){if(M<2*n+1)throw Error("exception mass");if(A.length){const [j,W]=A.at(-1);if(gap*2**(n-j-1)<W)throw Error("spacing");}A.push([n,M]);}
 else{
  const out=D[at+1];
  if(!(0<out&&2*out<H&&D.at(-1)<=G))throw Error("certificate");
  cert++;
 }
 old=D;sum=M;G=Math.max(G,gap);
}
if(A.map(v=>v[0]).join()!=="1,3"||cert!==8190)throw Error([A,cert]);
console.log({A,cert});
```

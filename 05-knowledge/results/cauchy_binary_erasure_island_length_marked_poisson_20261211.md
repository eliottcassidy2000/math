# How long is an extreme erasure island?

Euler's binary-fit repair optimizes over one interval of minority labels inside the majority labels. Kaczynski's [lattice-Gumbel and Poisson law](kaczynski_binary_fit_erasure_lattice_gumbel_20261211.md) tracks the gain and the depth/location of its candidate record excursions, and [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1796999151555969) separates the maximum from the majority fluctuation. The additional observable here is the **length of the actual optimizing interval**, not the entire duration to the next record. The underlying extreme score is the local/segmental score studied by [Grusea and Mercier](https://arxiv.org/abs/1803.02769).

Fix independent increments \(+1\) with probability \(p>1/2\), \(-1\) with \(q=1-p\), and put \(\mu=p-q,\ \rho=q/p,\ v=4pq/\mu^3\). Stop at the first \(+1\) from zero, at time \(\tau\), with depth \(L=-\min_{0\le j\le\tau} S_j\). If \(L\ge h\), let \(\sigma_h\) be the first time at \(-h\). Let \(\ell\) be the length of a maximum-depth island within the excursion, from a visit to zero to a visit to the lowest point. For any fixed choice among these optimizing endpoints, the following holds.

**Length mark.** Conditional on \(L\ge h\), as \(h\to\infty\),
\[
 \left(L-h,\ \frac{\ell-h/\mu}{\sqrt{hv}},\
 \frac{\tau-\ell-h/\mu}{\sqrt{hv}}\right)
 \ \Longrightarrow\ (\mathrm{Geom}(\rho),Z_1,Z_2),
\]
where \(\Pr(\mathrm{Geom}(\rho)\ge j)=\rho^j\) for \(j\ge0\), and \(Z_1,Z_2\) are independent standard normals, independent of the geometric mark. In particular recoveries and the optimizing islands have the same first-order length, so using the whole record excursion would double the leading length.

If \(h=h_n\) with \(n\rho^{h_n}\to\lambda\in(0,\infty)\), these are independent marks on the earlier Poisson process of extreme starts, of rate \(\mu(1-\rho)\lambda\) on \((0,1)\). The marked process is asymptotically independent of the Gaussian majority count. Hence the Gaussian length assertion also holds for the winning island if a depth tie is broken using only location and depth, not its length. It need not hold with the same Gaussian law if one chooses the shortest of an entire set of depth-tied *excursions*. No finite-prime independence, deterministic Rule 30 center, or Pollock representation is claimed.

## Exact two-variable transform

The unrestricted upward first-passage generating function is
\[
 A(z)=\mathbb E[z^{\tau}]=\frac{1-\sqrt{1-4pqz^2}}{2qz},
 \qquad A=pz+qzA^2 .
\]
On paths stopped at the first \(-h\) before \(+1\), swapping upward and downward probabilities multiplies their weight back to the original law by \(\rho^h\), regardless of length. In the swapped (downward drifting) law, let \(K_h(z)\) be the defective transform for reaching \(-h\) before \(+1\), and \(F_h(z)\) that for the other outcome. The unrestricted transforms in the favored and disfavored one-step directions are \(A\) and \(\rho A\). First-boundary decomposition gives
\[
 A^h=K_h+F_h A^{h+1},\qquad
 \rho A=F_h+K_h(\rho A)^{h+1},
\]
so \(K_h=A^h(1-\rho A^2)/(1-(\rho A^2)^{h+1})\). The original walk from the first \(-h\) to \(+1\) is independent of that first segment and has transform \(A^{h+1}\). Thus exactly
\[
 \mathbb E[z^{\sigma_h} w^{\tau-\sigma_h};L\ge h]
 =\rho^h A(z)^h A(w)^{h+1}
       \frac{1-\rho A(z)^2}{1-(\rho A(z)^2)^{h+1}}.
\]
At \(z=w=1\) this recovers the gambler's-ruin depth law. At the unit-scale characteristic arguments \(z=e^{is/\sqrt{hv}}, w=e^{it/\sqrt{hv}}\), the rational factor divided by its value at 1 tends to one. Differentiating \(p e^{-\log A(e^u)}+q e^{\log A(e^u)}=e^{-u}\) gives mean \(1/\mu\) and variance \(v\) for a one-step passage. This yields the two-normal limit for \(\sigma_h\) and \(\tau-\sigma_h\).

## From passage duration to the real erasure length

Given \(L\ge h\), the law *up to* \(\sigma_h\) is the swapped downward-drift walk conditioned to reach \(-h\) before \(+1\), an event with probability bounded below. Any choice of the starting zero lies within a tight time of the start: the downward-drift walk visits level zero after time \(u\) with probability bounded by an exponentially decaying sum over times \(j\ge u\). The last visit to a depth minimum *after* \(\sigma_h\) is likewise tight relative to \(\sigma_h\), since the independent upward-drift walk must be weakly below its starting level there; another exponential bound applies. Thus \(\ell-\sigma_h=O_{\mathbb P}(1)\), uniformly in \(h\). These arguments bound all tied endpoints within one excursion at once.

For each fixed \(j\ge0\) the same Gaussian pair holds given \(L\ge h+j\). One can apply the formula at \(h+j\); replacing this threshold by \(h\) in the centering and length normalization costs \(o(1)\). The depth-ratio limit gives the geometric mark, and taking differences of the joint tails proves its independence from the two normals.

Use independent successive record excursions and deterministic indices \(i\le\lfloor\mu n\rfloor\) for the marked Poisson limit. The law of small numbers and uniform rescaling by record hitting times, as in Kaczynski's depth-only result, transfer the marks to physical starts. The incomplete terminal excursion and the fluctuation in the number of indices cost \(o(1)\) by an \(o(n)\)-window sandwich. To include the Gaussian majority count, consider a test of renewal counts at a deterministic index \(\mu n+O(\sqrt n)\). In the product over excursions, the cross term between a bounded Poisson mark test and the characteristic-function increment of the centered length divided by \(\sqrt n\) is bounded by a constant times
\[
 n^{-1/2}\mathbb E[(1+\tau)\mathbf 1_{\{L\ge h\}}]=O(h/n^{3/2}),
\]
by differentiating the exact transform. The sum of cross terms is negligible. This factors the renewal CLT from the Poisson Laplace functional. Inversion gives independence for the record count, and then for \(S_n\) since \(\max_{j\le n}S_j-S_n\) is tight (reverse the increments). The majority count is an affine function of \(S_n\) up to an event of vanishing probability. The tight competing sign lane is already ruled out by the logarithmically growing maximum depth.

## Marked tournament and three old transfers

Put the binary word on the consecutive arcs of a marked spine, orienting all nonconsecutive arcs identically forward. Changing a single bit is literally one reversal in the labeled tournament metagraph, and changes the optimal deletion count by at most one (delete the changed position to transfer a witness). The unmarked A000568 quotient cannot recover even the number of erasures: on five vertices the words \({+}{+}{+}{+}\) and \({+}{-}{+}{-}\) both produce the transitive tournament (in the latter case swap the two separate adjacent pairs). They need zero and one erasure, respectively. The marked spine is the phase/address data; global degree or tournament isomorphism is not a replacement for it.

- [S26 Irving–Omar walk generating-function transfer](https://github.com/eliottcassidy2000/math/commit/c3e73712e459869757073991d4c35db3f9b9421d) suggested retaining two generating variables until a cut is imposed. Here the cut is first arrival at depth \(h\), not a Hamiltonian decomposition.
- [THM-641 weighted two-anchor mass](https://github.com/eliottcassidy2000/math/commit/4d965ee4e8532ad6d7b84d37deb6434c0bc7e980) suggested checking the joint mark instead of assuming length and depth independence. The mixed transform shows the dependence at finite \(h\) and its disappearance after scaling.
- [S28 Collatz dyadic break process](https://github.com/eliottcassidy2000/math/commit/58b8699d899225233dcf9263b22f556001066ac3) found a failed renewal closure for a deterministic parity current. The renewal here is justified by stopping iid increments, not by an analogy. In particular Fermat's exact fair Rule 30 probe control does not supply the fixed biased law without further input.

A useful next step is to find an actually mixing arithmetic or dynamical spine with marked regeneration, or a counterexample to such a transfer. None of the shear moving-threshold volume results licenses replacing the exact integer lift by an independent walk.

## Replay

The exact check compares 4,824 coefficients from finite weighted-walk dynamic programming against the denominator-cleared formula, for both first depth hit and the complete record excursion, at four biases and depths 1 through 9.

```js
const N=66;
const zeros=()=>Array(N+1).fill(0n);
const mult=(a,b)=>{const c=zeros();for(let i=0;i<=N;i++)if(a[i])for(let j=0;j+i<=N;j++)if(b[j])c[i+j]+=a[i]*b[j];return c;};
const pow=(a,k)=>{let out=zeros();out[0]=1n;while(k--)out=mult(out,a);return out;};
let checks=0;
for(const [a,b] of [[2n,1n],[3n,1n],[4n,3n],[7n,2n]]) {
 const A=zeros(); A[1]=a;
 for(let n=2;n<=N;n++)for(let i=1;i<n-1;i++)A[n]+=b*A[i]*A[n-1-i];
 for(let h=1;h<=9;h++) {
  const hit=zeros(), joint=zeros();
  let unhit=new Map([[0,1n]]),deep=new Map();
  for(let n=1;n<=N;n++){
   const u=new Map(),v=new Map();
   const push=(m,k,w)=>m.set(k,(m.get(k)||0n)+w);
   for(const [s,c] of unhit) {
    if(s+1!==1)push(u,s+1,a*c);
    if(s-1===-h){hit[n]+=b*c;push(v,s-1,b*c);}
    else push(u,s-1,b*c);
   }
   for(const [s,c] of deep) {
    if(s+1===1)joint[n]+=a*c;
    else push(v,s+1,a*c);
    push(v,s-1,b*c);
   }
   unhit=u;deep=v;
  }
  for(const [actual,k] of [[hit,h],[joint,2*h+1]]){
   const P=pow(A,2*h+2), R=pow(A,k), S=pow(A,k+2);
   const C=mult(actual,P);
   for(let n=0;n<=N;n++){
    const lhs=a**BigInt(h+1)*actual[n]-b**BigInt(h+1)*C[n];
    const rhs=a*b**BigInt(h)*R[n]-b**BigInt(h+1)*S[n];
    if(lhs!==rhs)throw Error([a,b,h,n,k].join());
    checks++;
   }
  }
 }
}
console.log(checks);
```

# Exact one-bin worst-prior loss for the nested deadline channel

Follow-up to [Euler's uniform-prior output compression](https://github.com/eliottcassidy2000/math/blob/7950b51b143483a14bbac97cb564f79259378c62/research/gilbreath-deadline-output-uniform-prior-compression.md). In output Y|q uniform on [0,q], keep only the bin report. Suppose the input prior is supported on the full continuum of deadlines in a *single* bin [a,a+R], a>0. Put A=a/R. The exact supremum of information lost, in nats, is the unique positive c satisfying
`A c = exp(1-exp(1+c))`.
In particular with log width δ→0 the loss is asymptotic to exp(1−e) δ, not quadratic. This supplies a lower bound on every-prior guarantees for ordinary log binning whenever the deadlines are available throughout a bin (or sufficiently densely). No claim of an optimum unrestricted output quantizer or a prime law.

**Proof.** Write q=a+Rx. Earlier bins reveal no further information about x conditional on their index, since the conditional law within each earlier bin is uniform. The terminal bin is hit with probability x/(A+x), and inside it Y after rescaling is uniform on [0,x]. Write s=Ac and take the candidate marginal conditional density
`r(y)=exp(−1−c)/max(s,y)`, 0<y<1.
It integrates to one since exp(−1−c)(1+log(1/s))=1. For x≥s a direct integration gives x D(U[0,x] || r)=s+cx; for 0<x<s it gives x(log(s/x)+1+c)≤s+cx, the inequality following because x(log(s/x)+1) increases through x=s. Therefore each input's terminal hit probability times this divergence is ≤c. Averaging over any input prior upper-bounds the information lost, with equality when the conditional marginal is r and the prior is supported on x≥s. To realize equality take the terminal-hit tilted prior on [s,1] with density exp(−1−c)/x and atom exp(−1−c) at 1. Its uniform-mixture density is r. Undo the tilt by multiplying by (A+x)/x and normalizing. Finally cA increases from zero to infinity while the defining right side decreases from exp(1−e) to zero, proving uniqueness and A c→exp(1−e) as A→∞. The equation A=1/(exp(δ)−1) yields the stated small-bin law. This is the *output* direction, distinct from the quadratic sharp *input-menu* bound or the continuous optimal prior for the uncompressed channel.

Replay by direct bisection (δ, c/δ):
```js
for(const d of [1,.5,.1,.01,.001]) {
  const A=1/Math.expm1(d);
  let l=0,h=1/A;
  for(let j=0;j<60;j++){
    const c=(l+h)/2;
    if(A*c<Math.exp(1-Math.exp(1+c)))l=c;else h=c;
  }
  const c=(l+h)/2,s=A*c;
  if(Math.abs(Math.exp(-1-c)*(1-Math.log(s))-1)>1e-12)throw Error("normalization");
  console.log(d,c/d);
}
```

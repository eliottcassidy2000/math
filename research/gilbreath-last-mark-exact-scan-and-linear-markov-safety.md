# Last-mark anchors give an exact scan, and linear-time Markov wall safety

[Euler's overlap grid](https://github.com/eliottcassidy2000/math/blob/b176ef07ebeb8ab8bc6c2439d236f327949baaae/research/gilbreath-dependent-mark-overlap-scan-bound.md) replaces one test per endpoint by a smaller cover. The final windows also admit an **exact** last-mark parametrization. It yields a sharp logarithmic threshold for full scans and a separate exact all-prefix calculation for arbitrary first-order Markov marks.

We use the [cap-three final-window criterion](gilbreath-cap-three-full-wall-minimum-parity-preserving-edits.md): after the mandatory initial prefix, each window I_N=[L_N,N], with L_N=N−k_N+1 in one-based indices, must contain an inner mark. Nothing below assumes those marks are genuine prime-gap heights.

## One event per actual mark, not per window

For position a let R(a) be the first endpoint N with L_N>a, or infinity if none. On a fixed Pascal parity tape, R(a) is the first time the wall has accumulated a run of a zeros (counting the current terminal zero-run length). Once the starter is fixed, a failure is equivalent to some marked position a with no mark at any site a+1,…,R(a), for finite R(a). If a window fails, take the last mark strictly before its left edge. The earliest window clearing that mark ends no later than the diagnosed failed window and also contains no mark. Conversely such an anchored all-extreme run fails at R(a). The forced starter mark supplies any needed first anchor.

For independent, potentially nonidentical marks of probabilities p_j, put
```
 r_a = product_{a<j≤R(a)} (1−p_j)   for R(a)<infinity,
 r_a = 0                           otherwise.
```
With the initial wall compatible and finitely many initial sites protectable with positive probability, assume p_j>0 after the starter and sum p_j=infinity. Then **positive infinite safety holds iff sum_a p_a r_a converges**. When the series diverges, anchored failure indicators have nonpositive pairwise covariance: for a<b≤R(a) the two events are incompatible (a requires b extreme, b requires b marked); otherwise their site sets are disjoint. Each tail with diverging expectation therefore has probability one of at least one failure, by the second-moment bound. For convergence, choose arbitrarily large K with r_K small, possible because sum p_a diverges while sum p_a r_a is finite. Condition that the optional sites of the initial prefix through K are all marked, which makes that prefix safe. Earlier anchors cannot then fail. The conditional remaining failure probability is at most r_K+sum_{a>K}p_a r_a, made less than one. The condition sum p_j=infinity matters: a sequence with only finitely many marks almost surely can still face windows escaping every initial segment even if the weighted series converges.

A process with conditional mark floor p_j stochastically dominates the independent p_j process (couple each step by its conditional Bernoulli quantile). Safety increases under insertion of optional marks. Thus convergence is sufficient for any such dependent process, without a mixing assumption; a conditional ceiling gives the opposite comparison. The forced initial prefix is handled before this comparison.

## The second-log threshold for a full homogeneous scan

For every length-ell window wholly inside a block of length T, with independent mark probability p, 
```
mu = (T−ell) p (1−p)^ell.
```
A boundary window gives upper bound mu+(1−p)^ell; the anchored events give lower bound mu/(1+mu). In particular use independent dyadic blocks, ell=floor(c T^tau), 0<tau<1, and
```
p ell = (1−tau) log T + B log log T.
```
Since p² ell=o(1), mu is comparable to (log T)^(1−B). The shell failure probabilities sum **iff B>2**. At B≤2 failures occur infinitely often by independence of the blocks; B>2 gives positive probability after handling the finite prefix. A conditional floor at the same level gives the sufficient side by stochastic domination. This sharpness is for full window scans: a specified disjoint test family has a different second-log charge. It is not an assertion about the prime transfer.

## Exact finite safety probability for inhomogeneous Markov marks, no grid

Keep the mass of histories ending in mark 1 separate from those ending in 0. For the latter, queue their masses indexed by their last 1. To append a 1, combine both masses using the 11 and 01 transition weights; no surviving history can fail this step. To append a 0, multiply all queued masses by the common 00 weight, add the 10 branch indexed by the preceding site, then remove indices a<L_N. Those and only those histories fail for the first time. Removed entries never need to reenter even if L_N later decreases.

Use one running scaling factor for the common queue multiplications, and a normalized running sum. When 00 is zero, clear the old queue. Each index enters and leaves once, giving **O(N) exact arithmetic operations after L_N is known**, for arbitrary nonnegative inhomogeneous Markov bonds, including zeros. If weights are not normalized, divide by the unrestricted path weight. For actual supplied parity the Lucas butterfly computes L_N in O(N log N) binary operations. This computes the probability of the entire synthetic cap-three wall being safe, not just dying at one prescribed fold.

```js
const G=(a,b)=>b?G(b,a%b):a<0n?-a:a;
function F(a,b=1n){let g=G(a,b);return [a/g,b/g]}
const add=([a,b],[c,d])=>F(a*d+b*c,b*d),mul=([a,b],[c,d])=>F(a*c,b*d);
const sub=(x,[a,b])=>add(x,[-a,b]);
const inv=([a,b])=>F(b,a);
function scan(L,B){
 let V=F(1n),g=F(1n),S=F(0n), Q=[],head=0;
 for(let n=1;n<L.length;n++){
  const [[a,b],[c,d]]=B[n-1], old=V;
  V=add(mul(V,F(d)),mul(mul(g,S),F(b)));
  if(a===0n){Q=[];head=0;g=F(1n);S=F(0n);}
  else g=mul(g,F(a));
  const w=mul(mul(old,F(c)),inv(g));Q.push([n-1,w]);S=add(S,w);
  while(head<Q.length&&Q[head][0]<L[n])S=sub(S,Q[head++][1]);
 }
 return add(V,mul(g,S));
}
let seed=725;const rnd=n=>(seed=(Math.imul(1664525,seed)+1013904223)>>>0)%n;
for(let N=2;N<=10;N++)for(let t=0;t<100;t++){
 const L=Array.from({length:N},(_,j)=>rnd(j+1)),B=Array.from({length:N-1},()=>Array.from({length:2},()=>Array.from({length:2},()=>BigInt(rnd(7)))));
 let sum=0n;for(let mask=1;mask<1<<N;mask+=2){
  const x=Array.from({length:N},(_,i)=>mask>>i&1);
  if(x.some((_,j)=>!x.slice(L[j],j+1).some(Boolean)))continue;
  sum+=B.reduce((s,b,i)=>s*b[x[i]][x[i+1]],1n);
 }
 const a=scan(L,B);if(a[0]!==sum||a[1]!==1n)throw Error([N,t]);
}
```

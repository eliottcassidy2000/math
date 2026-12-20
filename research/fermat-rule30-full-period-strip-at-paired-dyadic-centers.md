# The full right-edge clock strip cancels at paired stationary Rule 30 times

This sharpens the cutoff in the [Rule 30 Prize Kit's DyadicSources result](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/equivalents/Rule30Equivalents/DyadicSources.lean). It concerns the actual stationary center from the fixed single black seed, at two sampled times per scale. It does not imply nonperiodicity, a frequency, or a Gilbreath bound.

Write X_d(t)=cell(t,t−d), with X_d=0 for d<0. The forward equation is X_d(t+1)=X_d(t) XOR (X_(d−1)(t) OR X_(d−2)(t)). Let S_d(t)=X_d(t)(1+X_(d−1)(t)) over F₂. In the moving coordinate this gives Rule 90's factor 1+z² with added source zS. At stationary time n>0 the single-seed linear term is zero: for n odd there is no degree n, and for n positive even the central binomial coefficient is even. A source at depth d can contribute only if d≤n−1 and n−1−d is even. Set k=(n−1−d)/2. By Lucas its contribution is precisely
```
C_d(n) = XOR over 0≤h<n and (h & k)=k of S_d(n−1−h).
```

## Free-bit block cancellation at arbitrary times

Suppose S_d has period dividing P=2^b, and the bit b of k is zero. In any complete aligned block of h of length 2P, pair h and h XOR P. Both are selected or neither is selected, because k does not require bit b; the two source times differ by P. Every complete block vanishes. **Only h in [n−(n mod 2P),n) need be read**, with the filter (h & k)=k still applied. This also applies to any time-periodic marked source for the same Pascal kernel. More data about a source's period can remove more complete blocks; it cannot justify discarding the boundary block.

## A matched odd/even center formula

Let H=2^e and D(H) be the first moving depth with X_D(H)≠X_D(0). It exists: the opposite edge is active since rule 30 sends 001 to 1, so X_(2H)(H)=1. For every depth d<D(H), the prefix ends at the seed again at time H, hence every coordinate and source on that prefix is H-periodic. The state at t=H−1 on this prefix is all ones: a single update of the all-ones prefix with zero outside on the low-depth side gives (1,0,...,0), and the finite triangular update is bijective. In particular S_0(H−1)=1 and S_d(H−1)=0 for 0<d<D(H).

- At n=2H, all eligible k<H. Free-bit cancellation at bit e removes the complete block [0,2H); every d<D(H) contributes zero.
- At n=2H−1, all eligible k<H again. Complete [0,2H−1) to [0,2H) using the periodic extension of S_d. The single extra h=2H−1 is selected for every such k and uses time −1, or H−1 in the period. The completed block cancels, so the shallow contribution is precisely the omitted source. Only d=0 survives, contributing one.

Thus c(2H−1)=1 XOR the sum of eligible C_d(2H−1) at d≥D(H), and c(2H) is the sum of eligible C_d(2H) at d≥D(H). This is a cutoff at the *actual* moving period break, not simply the universal d≤e cutoff. For H=1024 the first break is d=27: the published d≤10 shallow strip expands to d≤26 on the odd sample, and the same enlarged strip vanishes on its even neighbor.

The proof uses an opposite edge only to show D(H) exists. It uses the moving clock to cancel intermediate terms in a stationary quantity; it does not replace the deep part by a moving-edge observable. The next test is to evaluate that deep part on residue-matched samples from different scales.

## Transfer boundary to the prime-difference triangle

The cancellation uses both a named parity channel and a time-periodic source. The [marked K4 XOR atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-k4-xor-and-gilbreath-even-block-restart.md) and the [256-rule comparison](https://github.com/eliottcassidy2000/math/blob/a064f4882d73213ddb612a9222975e0a093a50a8/research/fermat-wolfram-256-rule30-gilbreath-edge-atlas.md) supply the parity carrier. Neither supplies a periodic *integer* source for the actual primes. Even where a finite guard distribution can be recovered from named data, it does not manufacture a consecutive-prime tape.

## Replay

The following computes the actual finite forward orbit: 8,177 depth checks at the paired times and 3,292 arbitrary-time block checks. The proof above supplies the all-scale statements.

```js
function replay() {
const E=10, N=2**(E+1);
function advance(x,w) {
  for(let d=w-1;d>=1;d--) x[d]^=x[d-1]|(d>1?x[d-2]:0);
}
const state=new Uint8Array(N+1); state[0]=1;
const A=[state.slice()];
for(let t=1;t<=N;t++){advance(state,N+1); A.push(state.slice());}
const nu=[0,1], x=new Uint8Array(64);
for(let e=0;e<=E;e++){
  const H=2**e; x.fill(0);x[0]=1;
  for(let t=0;t<H;t++)advance(x,x.length);
  nu[e]=x.findIndex((b,d)=>d>0&&b);
  if(nu[e]<1)throw Error("clock bound too short");
  // Inverse-time point verified directly by a forward step from all ones.
  const prev=new Uint8Array(nu[e]).fill(1);
  advance(prev,prev.length);
  if(prev.some((bit,d)=>bit!==+(d===0)))throw Error("all-one row");
  if(A[H-1].slice(0,nu[e]).some(b=>!b))throw Error("source baseline");
}
let checks=0, bandChecks=0;
function run(n,d,b=-1) {
  const m=n-1-d;
  if(m<0 || m%2) return 0;
  const k=m/2;
  let lo=0;
  if(b>=0) {
    const u=2**b;
    if(k&u) throw Error("not a free bit");
    lo=n-n%(2*u);
  }
  let s=0;
  for(let h=lo;h<n;h++) if((h&k)===k) {
    const row=A[n-1-h]; s^=row[d] & (1^(d?row[d-1]:0));
  }
  return s;
}
for(let e=0;e<=E;e++) {
  const H=2**e, f=nu[e];
  for(const n of [2*H-1,2*H]) {
    let all=0,deep=0;
    for(let d=0;d<n;d++) {
      const s=run(n,d); all^=s;
      if(d>=f)deep^=s;
      else if(s!==+(n%2===1&&d===0))throw Error("shallow layer");
      checks++;
    }
    if(A[n][n]!==(all^+(n===0))||A[n][n]!==(deep^(n&1)))throw Error("center");
  }
}
for(let n=1;n<=255;n++)for(let d=0;d<n;d++){
  const m=n-1-d;if(m%2)continue;const k=m/2;
  for(let b=0;b<=E&&2**b<=n;b++)if(d<nu[b]&&!(k&(2**b))){
    if(run(n,d)!==run(n,d,b))throw Error("block censor");
    bandChecks++;
  }
}
return {nu,checks,bandChecks};
}
console.log(JSON.stringify(replay()));
```

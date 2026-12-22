# Early approximate mixing for every nonlinear edge-permutive ECA

**Theorem (uniform, all depths).** For a depth-k directional inverse stack driven by iid fair letters, let d_k(t) be the largest total-variation distance between its time-t laws from any two free entering states. For all eight nonlinear left-permutive Boolean masks and their reflected rules, every t>=2 and 0<z<1 with A=1/2+z+z²,

    d_k(t) <= min(1, 2(1+z)^2 z/[A(1-z²/A)^2] * A^k z^{-(2k-t)}).

Taking z=1/10 gives d_k(ceil(9k/5)) <= 0.411*(0.61*10^(1/5))^k for k>=2, exponential convergence (base <0.967). More generally every time tk with t/k > 1.78496 is sufficient for exponential approximate mixing, by maximizing log(A)/log(z); the explicit z=.1096 proves any slope > 2-log(A)/log(z). The optimized number is an upper bound, not the true cutoff. Thus precise 2k mixing of Rule30 and 210 is not an approximation barrier. This is not a physical common-raw-drive reset or a deterministic impulse center theorem.

## Literal causal cone, no independent-network assumption

Use the conventions in [Gauss's fair 2k theorem](https://github.com/eliottcassidy2000/math/blob/684c144f9db6b21a92e1b54d4f87966d7158049e/research/gauss-rule30-inverse-reset-language-and-linear-mixing.md). Number output streams from the highest (deepest output) layer, i=0,...,k-1, with initial two symbols z_i(-1),z_i(0). At positive times the lower direct relation is

    z_(i+1)(s) = z_i(s) XOR f(z_i(s-1), z_i(s-2)).

Given the current state, new highest output is a permutation of the fair raw letter. Couple any two starts using identical highest output stream after time zero, which is iid fair in each marginal. Their raw input words may differ. No prehistory compatibility is needed.

If a cell differs, trace backward: take a differing newest parent if available; otherwise take a differing middle parent if available; otherwise only oldest can differ, and middle is common and is the unique Boolean value at which f is permutive in its second coordinate. Thus every disagreement in a boundary observation at time t or t-1 has a directed path from an initial cell at time -1 or 0. Along a forward path, one row costs time increment 0,1,2; a +2 edge requires a gate at the intermediate time in the first copy. These gate times strictly increase along any path even with repeated zero-time moves. At each positive time the gate symbol equals the new common fair highest output XOR a past-measurable bit. Consequently any fixed path with j +2 moves has probability at most 2*2^(-j), the factor two allowing one time-zero gate. This uses conditional fairness at successive distinct times, NOT independence of all overlapping gates.

Let a path length be L and define its deficit from 2L to be delta. The weighted polynomial for one move is A(z)=1/2+z+z², giving weight 1/2 for time increment 2, weight 1 for increments 1 and 0. The exact path union bound for fixed endpoints is twice the coefficient [z^delta] A(z)^L. Bound it by 2 z^-delta A(z)^L. For a fixed L the starting layer may be any of k-L sites; ending times t-1,t and starting times -1,0 contribute z^(t-1)(1+z)^2. Therefore, with R=A/z²>1,

    d_k(t) <= 2 z^(t-1)(1+z)^2 sum_(L=0)^(k-1) (k-L) R^L
           <= 2 z^(t-1)(1+z)^2 R^(k-1)/(1-1/R)^2.

This proves the displayed result by algebra. Distance from any start to the stationary law is no larger (average over the stationary starting state). At time 2k-1 only a single all-+2 path from time zero to the bottom old bit can survive. Its probability is 2^(1-k), no factor two. This matches the upper bound in Weil's signed extreme-pivot theorem; his signed cancellations give the exact smaller distances for specific rules. Here the longer deficits allow +0/+1 branches and account for their multiplicity and shared information.

## Sparse lower-cut replay: extending Weil 20 to 23

The independent signed extreme-pivot calculation for AND mask 8, and its complemented mask 1, yields the following additional nonzero signed weights at 2k-1. Distinguish starts with oldest highest-history bit 0 or 1 and other highest bits fair. Only the bottom older bit can differ; all k-1 middle gates must be 1. Enumerating the even top positions determines the gate-constrained odd positions successively; the final odd position stays free. Thus there are 2^k active suffixes. For every other boundary address sum +/-1 according to bottom older bit with oldest input zero. Nonzero signed mass witnesses distinct conditional laws. If mixing held at 2k-1 from every initial state, it would also hold from the two mixtures of initial states obtained by conditioning an iid bi-infinite highest-output history on that oldest bit, contradiction.

| k | nonzero addresses | L1 signed mass | max weight |
|---:|---:|---:|---:|
|21|334|436|4|
|22|426|564|4|
|23|526|708|8|

This extends the finite exact mixing-time classification for masks1/8 to depth23, not all depths. Agree with [Weil](https://github.com/eliottcassidy2000/math/blob/54d2a2ae0b701b3a873dd90b120ff99242517f00/research/weil-rule30-extreme-pivot-signed-leakage-depth20.md) through depth20. Finite controls: 18,464 pair-versus-zero exact law checks through 6 layers across all eight nonlinear masks, using integers and the analytic envelope (floating evaluation only for comparing envelope, no fit).

## Three archive routes read for this pass

- [Weighted Delannoy five-slot Ferrers limit](https://github.com/eliottcassidy2000/math/commit/90d7e500ef9eb6af3900c1acfd9a7345f1e449ab): compresses two-color neighboring swaps into weighted moves. Here the literal deficit alphabet has three steps and one half-weight.
- [October THM-4565 offset Collatz two-reader saturation](https://github.com/eliottcassidy2000/math/commit/27d1d417b484c98277164b60c6775e0511c9cc94): fresh versus re-read bit is distinguished by the physical read offset. In the path proof, strict increase of the positive gate times is what permits fresh fair bits; arbitrary adjacent paths do not have independent gate indicators.
- [Gilbreath weighted matching right seam](https://github.com/eliottcassidy2000/math/commit/10a6d9b634b99284837cf063148fec9dad961b82): respects shared neighboring weight rather than treating two local certificates as independent. The path count likewise bounds a literal possible cause, not a globally independent board. These are structural correspondences, not proofs of Collatz/Gilbreath.

Hadamard's [square-root common-drive reset for 210](https://github.com/eliottcassidy2000/math/blob/713a22bd7f051803f0a66699157ae2e1f01e016d/research/hadamard-rule210-exact-square-root-reset-pascal-staircase.md) motivates separating all three contracts: exact mixing, approximate mixing, and deterministic synchronized input.

## Replay (JavaScript)
```js
function drive(s,b,k,f){let out=0;for(let l=0;l<k;l++){let p=s>>(2*l)&3;out|=((p&1)*2+b)<<(2*l);b^=f>>((p&1)*2+(p>>1))&1;}return out;}
function hist(s,t,k,f){let h=Array.from({length:1<<(2*k)},()=>0);h[s]=1;for(let i=0;i<t;i++){let g=h.map(()=>0);for(let j=0;j<h.length;j++)if(h[j])for(let b=0;b<2;b++)g[drive(j,b,k,f)]+=h[j];h=g;}return h;}
function bound(k,t,z=.1){let A=.5+z+z*z;return 2*(1+z)**2*z/A/(1-z*z/A)**2*A**k*z**(-(2*k-t));}
function run(){let checks=0,rat=0,near=[];for(let k=1;k<=6;k++)for(let f of [1,2,4,7,8,11,13,14]){for(let t=Math.max(1,2*k-3);t<=2*k;t++){let h=hist(0,t,k,f),max=0;for(let j=0;j<(1<<(2*k));j+=(k<=4?1:Math.ceil((1<<(2*k))/127))){let g=hist(j,t,k,f);let tv=h.reduce((s,x,i)=>s+Math.abs(x-g[i]),0)/2**(t+1);if(tv>Math.min(1,bound(k,t))+1e-10)throw Error(JSON.stringify({k,t,f,j,tv}));checks++;max=Math.max(max,tv);}if(t===2*k-1)near.push([k,f,max]);}}return{checks,near}}

console.log(run());
function signed(k,f){let counts=new Map;const rows=Array.from({length:k},(_,j)=>new Uint8Array(2*(k-j)));let parity=[0,0];function append(i,b){rows[0][i]=b;for(let l=1;i>=2*l;l++){let a=rows[l-1],j=i-2*l;rows[l][j]=a[j+2]^(f>>(2*a[j+1]+a[j])&1);}}function dfs(j){if(j===k){let s=0;for(let l=0;l<k;l++){let i=rows[l].length-2;s=(s*4)+2*rows[l][i]+rows[l][i+1];}let sign=(s%4>=2)?-1:1,key=s-(s%4>=2?2:0);counts.set(key,(counts.get(key)||0)+sign);return;}
for(let b=0;b<2;b++){append(2*j,b);append(2*j+1,0);if(j<k-1){let g=rows[j][1];if(!g)append(2*j+1,1);dfs(j+1);}else{dfs(j+1);append(2*j+1,1);dfs(j+1);} }}
append(0,0);append(1,1);dfs(1);let sig=[...counts].filter(([s,c])=>c);return {k,f,keys:counts.size,support:sig.length,l1:sig.reduce((s,x)=>s+Math.abs(x[1]),0),max:sig.reduce((m,x)=>Math.max(m,Math.abs(x[1])),0),sig:sig.slice(0,16)};}
for(let k=2;k<=23;k++) console.log(signed(k,8));
```

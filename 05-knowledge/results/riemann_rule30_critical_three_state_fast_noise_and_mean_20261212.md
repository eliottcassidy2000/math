# Fast noise in the critical Rule 30 chain leaves a three-state damage clock

December 12, 2026. Start with the stationary seven-state critical occupation law of [Hadamard](https://github.com/eliottcassidy2000/math/commit/384daaaadf656c6ac15a660aaa959ab9eb9d51a3) and [Kaczynski](https://github.com/eliottcassidy2000/math/commit/0f2e920b15f77c7920f72018401b602aa383a924). Keep the target-switching rate τ>0 fixed and let the noise rate λ tend to infinity **after** taking the critical spatial limit. The seven-state damage readout reduces to a three-state occupation law. Its atoms are at **0, 4/9, and 1**, with masses **(1/3, 1/2, 1/6) × exp(−τ)**, respectively. The new 4/9 atom comes from rapid averaging over the three phases of a long one-run. The two-zero-basin mark survives; averaging all zero runs to the same constant would erase both of their atoms.

## An exact coarse Markov state, even before averaging

Use states 0,…,6 in Hadamard's order. Split them into Z0={2,3}, Z1={0,1}, O={4,5,6}. Within a zero run, noise only drives 0→1 and 2→3, both at rate λ. Thus Z0 means an eventual zero-damage basin, Z1 an eventual full-damage basin. The total rates from either member of either zero group to O are τ. From every phase in O, the rates to Z0 and Z1 sum separately to 2τ/3 and τ/3, regardless of λ or of the current phase. The block label is therefore an exact Markov chain:
```
Z0 → O at τ; Z1 → O at τ; O → Z0 at 2τ/3 and → Z1 at τ/3.
```
Its stationary distribution is (1/3,1/6,1/2). The three-state **label** is exact, but its reward is not the exact seven-state reward at finite λ.

Use the same coarse path for every λ, with each zero-run basin mark sampled independently of the incoming one phase conditional on a switch into a zero run. In zero runs, the integral of the reward difference from the eventual basin has expected absolute value at most (1+τ)/λ, including the initial run. In one runs the fast phases evolve by the λ-scaled generator L with rows
```
[-1, 2/3, 1/3]
[1/3, -1, 2/3]
[2/3, 1/3, -1].
```
Its uniform stationary distribution averages (0,2/3,2/3) to 4/9. Conditional on any coarse path with finitely many switches, each positive-length one interval has this average in the λ limit, uniformly in its entrance phase. Thus the limiting reward vector is (0,1,4/9). A path without switches produces exactly the three stated atoms. Conditional on a positive number of jumps, the continuously distributed holding durations lie in a simplex and the integral is a nonconstant linear function on it, since adjacent rewards differ. No further atoms occur.

## A Gaussian correction on the random one-run time

Write A_λ for the seven-state damage integral and A_∞ for the coarse integral on the same path. Write T1 for the total time in O during the unit window. Jointly with that coarse path,
```
sqrt(λ)(A_λ − A_∞)  ⇒  N(0, (8/63) T1), conditionally on the coarse path.
```
The variance is zero when there is no one-run. For the centered phase reward f=(−4/9,2/9,2/9), the uniform variance is 8/81. The two nonconstant eigenvalues of L are −3/2±i sqrt(3)/6; hence the stationary correlation integral gives asymptotic variance 2·(8/81)·(3/2)/(9/4+1/12)=8/63. Equivalently use the bounded Poisson equation solution and the martingale central limit theorem on each one-run. Entrance effects are O(1/λ), and the Gaussian limit is the same uniformly over the three entrance phases. Conditional on a realized coarse path, its switch durations can be held fixed because the true-bit switch hazard is the same in every state and the destination basin mask is independent of the fast path at one-to-zero switches. Iterating the segment limit over its finitely many intervals gives independent Gaussian contributions conditional on the coarse path. The transient zero-run integrals vanish after multiplication by sqrt(λ). This is an iterated limit of the seven-state law, not a claim that N,τ,λ may all vary simultaneously.

## Exact mean throughout the sweep

For x=λ/τ, the stationary mean damage fraction is
```
m(x) = (51x+159x²+158x³+49x⁴) /
       [6(1+x)(3+27x+48x²+21x³)].
```
Indeed the zero-box masses are π₀+π₁=1/6 and π₂+π₃=1/3. Individual balance gives π₀=π₄/[3(1+x)] and π₂=(1/2−π₄)/[3(1+x)]. Substituting in the balance equations for phases 4 and 5 gives π₄=(3+15x+21x²+7x³)/[2(3+27x+48x²+21x³)], from which the reward mean follows. The derivative numerator after removing a positive constant and denominator has coefficients (153,954,2367,3030,2076,672,63), so the mean increases strictly. It starts at slope 17/6 and approaches 7/18 from below. The initial slope agrees with [the sparse single-flip damage asymptotic](https://github.com/eliottcassidy2000/math/commit/187e61ec87227b123098befe054bc4d525f89d16); the plateau comes from the different, interacting critical regime.

## Three archive draws

- [Exact Markov inverse reset clock](https://github.com/eliottcassidy2000/math/commit/611fe8f72d9d4587a9c363e6c52daed433bc181c): do not discard the phase inside a long run before deciding how the run ends.
- [Six-step Collatz rotations and the marked six/seven gate](https://github.com/eliottcassidy2000/math/commit/f8d48c62001705ea59148182d3aa81563f7fa063): a finite cyclic phase can average quickly while its exit mark propagates into the next block.
- [Nonbinary Benford phase mixing](https://github.com/eliottcassidy2000/math/commit/6c437dc8463fc754b3a53cd5b08ed2aeb344e13a): the averaging scale and the retained phase chart must be treated separately. Here the survivor is a basin mark, not an original one-run phase.

## Replay

Checks 63 stationary generators, the exact strong lumping, the monotonic mean polynomial, and the phase fluctuation constant.

```js
function model(t,l){return [
 [-3*(t+l),3*l,0,0,3*t,0,0],
 [0,-3*t,0,0,0,0,3*t],
 [0,0,-3*(t+l),3*l,0,3*t,0],
 [0,0,0,-3*t,3*t,0,0],
 [t,0,0,2*t,-3*(t+l),2*l,l],
 [0,t,t,t,l,-3*(t+l),2*l],
 [0,t,t,t,2*l,l,-3*(t+l)]
].map(r=>r.map(x=>x/3));}
const bins=[[2,3],[0,1],[4,5,6]],reward=[0,1,1,0,0,2/3,2/3];
const targets=t=>[[-t,0,t],[0,-t,t],[2*t/3,t/3,-t]];
const stat=x=>{
 const u=1+x,D=3+27*x+48*x*x+21*x*x*x;
 const a=(3+15*x+21*x*x+7*x*x*x)/(2*D);
 const b=((x*u-1)*a+(x*u+1)/2)/((3+4*x)*u);
 const q=x*(51+x*(159+x*(158+49*x)))/(6*u*D);
 const p0=a/(3*u),p2=(1/2-a)/(3*u);
 return [[p0,1/6-p0,p2,1/3-p2,a,b,1/2-a-b],q];
};
let steps=0,max=0;
for(let i=-3;i<=3;i++)for(let j=-4;j<=4;j++){
 const t=10**i,l=10**j,Q=model(t,l),W=targets(t);
 bins.forEach((B,a)=>B.forEach(v=>bins.forEach((C,b)=>{
  if(Math.abs(C.reduce((s,k)=>s+Q[v][k],0)-W[a][b])>1e-8)throw Error("aggregation");
 })));
 const [P,u]=stat(l/t);
 max=Math.max(max,...P.map((_,j)=>Math.abs(Q.reduce((s,r,i)=>s+P[i]*r[j],0))));
 if(Math.abs(P.reduce((s,p,i)=>s+p*reward[i],0)-u)>1e-13)throw Error("mean");
 steps++;
}
if(max>1e-8)throw Error("stationarity");
const a=[0,51,159,158,49],b=[3,30,75,69,21],poly=Array(8).fill(0);
a.forEach((x,i)=>b.forEach((y,j)=>{if(i+j)poly[i+j-1]+=(i-j)*x*y;}));
if(poly.some(x=>x<0)||poly[0]<=0)throw Error("monotonicity");
const f=[-4/9,2/9,2/9],V=f.reduce((s,x)=>s+x*x/3,0);
const s2=2*V*(3/2)/((3/2)**2+3/36);
if(Math.abs(s2-8/63)>1e-15)throw Error("variance");
console.log({steps,max,poly,s2,mean1:stat(1)[1],high:stat(1e8)[1]});
```

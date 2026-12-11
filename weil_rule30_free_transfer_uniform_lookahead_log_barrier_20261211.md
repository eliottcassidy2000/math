# The uniform lookahead threshold for the free no-11 transfer

Consider one infinite free triangular transfer: at every binary-tree node independently choose whether the next physical bit is flipped on its way to the legal output. Legal words avoid 11. The terminal state is the preceding output bit. This is the **free** model of [Nemenyi's uniform construction](https://github.com/eliottcassidy2000/math/commit/dd68183c911602e8f704202ee7be9699731ade8d), not the physical Rule 30 transfer.

Let φ=(1+√5)/2 and let d∈(0,1/2) satisfy H₂(d)=1−log₂φ. At starting depth j, consider a guarantee simultaneous over **every legal committed history**, and every length-m local raw word, where the block should end in 0. Almost surely for one random transfer the local excess budget is at most O(log(j+m)). Conversely, at every sufficiently large starting depth there is one legal history ending in 0 and one raw continuation (all ones) that simultaneously forces extra cost at all horizons m. For any fixed c<c_* the lower bound is
```
d m + c min(m,log_φ j) − O(1),
c_* = −log(r_z)/θ − d = 0.403308…,
z=d/(1−d), θ=−log z, r_z=(z+√(z²+4z))/2.
```
Here log without subscript means natural log. In particular for horizons m(j)→∞, a uniform d+o(1) per-bit guarantee holds **iff** m(j)/log j→∞. Thus arbitrarily slowly superlogarithmic lookahead is enough; no fixed multiple of log j gives that *all-histories* guarantee on this random transfer. This does not rule out a policy which avoids bad histories, or a different specially designed deterministic transfer.

## Upper bound: amplify inside each subtree before taking the outer union

At length r, the [straight-line barrier argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796964536894649) gives success probability Ω(r^−5/2) for finding a legal return from 0 to 0 at cost ≤floor(dr) against any one fixed raw word. For clarity: the mean count of legal paths having this cost and staying above their linear cost trajectory is Ω(r^−3/2), from the binomial point mass and cyclic shift at a minimum. Conditional on such a path, a candidate sharing ℓ edges has remaining budget ≤(r−ℓ)floor(dr)/r. Its probability is at most a constant times φ^(−(r−ℓ)), by the binomial Chernoff bound after the paths diverge; the first divergent edge may be complementary, costing a factor at most two. There are O(φ^(r−ℓ)) candidate continuations, and summing over ℓ bounds the second moment by O(r) times the first. This gives the stated hit probability without pretending costs of different paths are independent.

Take L=ceil(C log(j+m)), or use the trivial bound m if L is too long. Buy an arbitrary legal return prefix of L ticks, then look across all Θ(φ^L) such prefixes for a cheap continuation. Their physical subtrees are disjoint, even conditional on the chosen prefix flips. Each prefix costs at most L. With C large, the failure probability for one starting history and one raw word is at most exp(−2(j+m)), because the number of independent continuation attempts overpowers (j+m) times r^(5/2). Union over at most 2^(j+m) pairs, then over depths and lengths and apply Borel–Cantelli. If the starting state is 1, force the first output to zero at cost at most one and use the state-zero bound. This one count works simultaneously at all scales; a staircase of blocks with prescribed superlogarithmic lengths can be stitched inside the same infinite transfer.

## Lower bound: a frozen Fibonacci prefix and a tail martingale

Fix a state-zero starting node. Against the infinite all-one raw continuation, freeze the first s flips to the identity **only along legal prefixes**. This takes O(φ^s) independent choices, not 2^s. In that prefix region each logical zero is a mismatch. The deterministic cost-weighted transfer, with weight z per mismatch, is
```
A_z = [[z,1],[z,0]].
```
Its Perron root is r_z as displayed above. After the freeze, release the flips to their original independent distribution. In this random region one-step expected growth of the cost-weighted count is μ_z=φ(1+z)/2. The defining entropy relation gives μ_z=exp(−θd).

For a quantitative statement let h be a positive right Perron vector of the ordinary Fibonacci adjacency matrix and set
```
W_n = μ_z^(−n) Σ_{legal paths to depth n} z^(path cost) h(end state).
```
From depth s onward it is a nonnegative martingale. Distinct siblings need not have independent costs; conditional first moments suffice. At release W_s≤C(r_z/μ_z)^s. If at *any* later length n a path has cost ≤dn+cs, then W_n≥min(h) exp(−θcs). The nonnegative martingale maximal inequality bounds the conditional probability of that event by
```
C' exp(−θ(c_*−c)s).
```
This makes a single trap work at every later horizon simultaneously, rather than having to choose a different bad subtree for each m. Before release, a no-11 prefix has at most ceil(m/2) ones, so its cost is at least floor(m/2). Also c_*<1/2−d since r_z>√z. The positivity of c_* follows from r_z<μ_z; for example d<0.06 implies z<0.064, r_z<0.29, whereas μ_z≥φ/2>0.8.

At global depth j there are Θ(φ^j) legal prefixes ending in zero. Conditional on all earlier flips, their future subtrees are independent. Choose s=floor(log_φ j−C₀), taking C₀ sufficiently large that the identity event costs at most exp(j log φ/2) in inverse probability. Conditional on that event the trap succeeds with probability tending to one. The probability that none of those exponentially many subtrees succeeds is summable in j. Borel–Cantelli gives the asserted bad starting history for all sufficiently large j. When m≥s, the excess lower coefficient can be any constant below c_*/log φ≈0.838109 per natural log of depth; the exact optimum coefficient is not asserted.

## Three older bridges and a small exact check

* [Tournament sphere/code synthesis](https://github.com/eliottcassidy2000/math/commit/7207e482906555e51f7315f95ef5b63c5349bb62) suggests asking which volume constraints are genuine; the local-growth trap adds information beyond one global covering sphere.
* [Minimum-map renewal at first descent](https://github.com/eliottcassidy2000/math/commit/5a798946cdb5b4dd88264c40a2b4197fff685ea824dbc0c4) treats stopping on a marked event rather than multiplying static frequencies. Here a martingale handles stopping at the first too-cheap horizon.
* [The Fibonacci/Pisot clock](https://github.com/eliottcassidy2000/math/commit/2e19c792d8369dbbef19c160ae1b5c54cb6424a0) distinguishes growth clocks by their recurrences. Here freezing the frontier changes the clock from φ(1+z)/2 to the Perron root of a weighted two-state transfer.

```javascript
const phi=(1+Math.sqrt(5))/2;
const h=x=>-x*Math.log2(x)-(1-x)*Math.log2(1-x);
let lo=0,hi=.5;
for(let i=0;i<55;i++){const d=(lo+hi)/2;if(h(d)<1-Math.log2(phi))lo=d;else hi=d;}
const d=lo,z=d/(1-d),theta=-Math.log(z),r=(z+Math.sqrt(z*z+4*z))/2;
console.log({d,r,c:-Math.log(r)/theta-d,perLogJ:(-Math.log(r)/theta-d)/Math.log(phi)});
let cases=0;
for(let m=1;m<=3;m++)for(let s=0;s<=m;s++){
 const words=Array.from({length:1<<m},(_,i)=>i.toString(2).padStart(m,"0")).filter(x=>!x.includes("11"));
 const cut=(1<<((1<<s)-1))-1,nodes=(1<<m)-1,den=16n;let total=0n,flips=0n;
 for(let f=0;f<(1<<nodes);f++) if(!(f&cut)){
  flips++;
  for(const word of words) {
   let raw=1,w=1n;
   for(const y of word){const x=Number(y)^((f>>(raw-1))&1);w*=x?den:1n;raw=(raw<<1)|x;}
   total+=w;
  }
 }
 const pre=words.reduce((u,x)=>u+den**BigInt([...x.slice(0,s)].filter(y=>y==="1").length),0n);
 if((total<<BigInt(m-s))!==flips*pre*(den+1n)**BigInt(m-s))throw Error("tilted first moment");cases++;
}
console.log(cases+" exact finite first-moment checks");
```

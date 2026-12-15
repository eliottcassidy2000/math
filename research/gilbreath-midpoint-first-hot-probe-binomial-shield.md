# The first warm read of a midpoint collar has a binomial shield

[The all-length cold reset](https://github.com/eliottcassidy2000/math/blob/9427866f9a227588bd6e0fe72d814f7cb885ba86/research/gilbreath-248-mixed-collar-bounded-continuations-one-bit.md) and [physical sentinel census](https://github.com/eliottcassidy2000/math/blob/d66810bf2920973d08c8a06e8e812c674301e5e9/research/gilbreath-248-synchronization-minimal-sentinel-sets.md) distinguish losing a state for good from merely not reading it. What if a long string of 0s and 4s is interrupted by a warm read rather than a sentinel 2? There is an exact threshold, distributed binomially across the binary preludes. It applies to both supplied 248-gap collar registers, and to an arbitrary independent binary block before a marked midpoint.

## Statement
Take a right-edge bank with r≥1 freely variable entries in {0,4}, followed by a common 2 and a shared suffix. Append any word W of t heights in {0,4}. Let s be the number of 4s in the right edge of W alone (empty edge at t=0). The forward edge update under a further nonnegative x is Q[0]=x, Q[j+1]=|Q[j]−E[j]|.

**The running value just after the marked 2 depends on the hidden block iff x>4s+4.** Thus even inputs first leak at 4s+6; all smaller even inputs give the same value to the entire shared suffix. The statement does not assert the leakage always reaches the final apex or that a warm input synchronizes the full edges. For the 2 input specifically, the entire varying prefix disappears, as in the local sentinel theorem.

More precisely, after W the prefix consists of the fixed t entries of the right edge of W, then r freely varying entries in {0,4}, then the common 2. For a completion with k extra 4s in its variable prefix, the value after the 2 is
```
x - 4(s+k) - 2         if x > 4(s+k)+4,
| (x mod 4) - 2 |      otherwise.
```
The expression uses the nonnegative real remainder mod 4 (integer inputs suffice here). The group indexed by k has multiplicity binomial(r,k). Hence for a known x one only needs to distinguish the k satisfying the strict first condition, merging every larger k for this marked read. In particular with two hidden bits the first leaking even x asks only whether their transformed pair is 00.

## Proof
Appending 0 or 4 changes the binary prefix by a triangular XOR map: divide by 4, and Q[j+1]=Q[j] XOR E[j]. The new prefix starts with the appended height; at the common 2 the new running height becomes 2 again. As the midpoint advances one step, the newly occupied shallow section is exactly the right edge of W; its dependency cones are wholly inside W. The unknown block is still free: once the incoming height is fixed, inversion recovers E[j]=Q[j] XOR Q[j+1] in normalized bits. This also explains the role of the physical 4-vertex XOR picture: two old free marks transport through a fixed overlapping cut without being independently reassigned.

Before the midpoint, the zero entries act as identity on a nonnegative carry. Each 4 acts by x ↦ |x−4|. If x exceeds 4(s+k)+4, all folds subtract 4 before the final subtraction of 2. Otherwise the carry lies in [0,4] by the time it reaches the midpoint; the subsequent value is exactly the distance from x mod 4 to 2, since any binary reflection preserves that distance. For x≤4s+4 this is independent of k. To check strict dependence above it, compare k=0 and k=1. Write y=x−4s>4. For 4<y≤8 the k=0 read is y−2 while the k=1 read is |y−6|, strictly smaller. For y>8 the reads differ by 4. No larger input can restore the equality at this cut.

The map from binary W to its right edge (in binary coordinates) is a bijection. This follows by induction: the first right-edge value gives its final letter, and along the edge XOR of each pair of consecutive entries reconstructs the previous edge. Therefore exactly binomial(t,s) words have threshold 4s+6 for even x. In particular the fraction of uniform binary words on which a given even x leaks is
```
2^(-t) sum_{0≤s≤min(t,floor((x−6)/4))} binomial(t,s).
```
The lower bound on the warm read is thus statistical only if the prefix distribution is supplied. An all-zero prefix keeps the threshold 6 for arbitrarily long t. No assumption of uniformity on the prime tape is made.

## Two collar consequences
For the [26-site eight-state register](https://github.com/eliottcassidy2000/math/blob/4d1da103bfda03e6e3f47d85815d8ecde1964311/research/gilbreath-moving-patch-minimal-future-sum-budget.md), bounded continuations in {0,2,4} need exactly one state bit for future cap predicates, even though the current cap never breaches: for fixed B the cold-prefix lemma and first-2 collapse remove the final two bits; (2,0,0) gives a breach iff B=1. No one- or two-letter bounded continuation breaches on either B. In the shorter collar the old singleton breach is already visible without appending. In either window the first warm signal above the threshold is only a reason to retain a dependent read, not a sufficient reason to reconstruct every toggle.

Archive threads: [the negative-Collatz two-clock encoding](https://github.com/eliottcassidy2000/math/commit/c91e7d49aa635d6794dac1de97c54d4989f3736a) retains just the phase that changes the next step; [the 998001 carry clock](https://github.com/eliottcassidy2000/math/commit/40aaa6ec4e78d541b0fec28366e03f4ca14facd0) separates a hidden carry from the coordinate revealing it; [the rooted tournament interface](https://github.com/eliottcassidy2000/math/blob/6ddaed50044066ddac53ccf481bea8479342a257/session195/rooted-interfaces/PROOF.md) treats the marked port and internal structure separately.

## Small replay of the exact threshold and the cold witness
```js
function step(E,x){const Q=[x];for(const e of E)Q.push(Math.abs(Q.at(-1)-e));return Q;}
let checks=0;
for(let t=0;t<=8;t++)for(let m=0;m<1<<t;m++){
  const W=Array.from({length:t},(_,j)=>4*(m>>j&1));
  const s=W.reduce(step,[]).filter(x=>x===4).length;
  const A=[0,1,2,3].map(k=>W.reduce(step,[4*(k&1),4*(k>>1),2,0]));
  for(let x=0;x<=4*t+20;x+=2){
    const responses=new Set(A.map(e=>step(e,x)[t+3]));
    if((responses.size>1)!==(x>4*s+4))throw Error([t,m,x]);
    checks++;
  }
}
for(const H of [2,6])for(const u of [0,1])for(const v of [0,1]){
  const E=[4*v,4*(u^v),2,0,0,0,0,2,2,0,2,2,2,0,0,0,2,2,2,0,0,0,H,0,H,0];
  const cap=w=>w.reduce(step,E).at(-1)>4;
  if(cap([2,0,0])!==(H===6))throw Error("cold witness");
  for(const x of [0,2,4])for(const y of [0,2,4])if(cap([x])||cap([x,y]))throw Error("witness length");
}
console.log(checks);
```

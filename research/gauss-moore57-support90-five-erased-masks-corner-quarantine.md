# Five erased packet masks quarantine all cross-packet ambiguity in their corner

Conditional on the 90-site equality word, with both named five-anchor incidence banks supplied. Erase any **five whole cross-coverage masks total**, split arbitrarily between the two signs. No pooled grid count, degree, or zero-packet contact is supplied to the decoder. Then every nonnegative real solution to the remaining incidence equations agrees with the actual cross-packet adjacency **outside the erased row by erased column rectangle**. Inside it, with these inputs alone, all entries can be set to arbitrary nonnegative values. This is an exact quarantine theorem and does not claim a second Moore completion.

This differs from [Lagrange's one-shore linear repair](https://github.com/eliottcassidy2000/math/blob/7923db5424b832e0ef4f8fbb82daed7de76d0379/research/moore57-named-cross-packet-margins-nine-erased-packets.md), from [the erased-margin ambiguity](https://github.com/eliottcassidy2000/math/blob/4db5f4880f45c4b9dcfa16ed732531372f8c6d0a/research/weil-moore57-two-margin-code-distance-ten-and-mixed-mask-defect.md), and from [Tate's sharp three-erasures result with degrees](https://github.com/eliottcassidy2000/math/blob/c9a8a477be022382d892f8278e2dae53fcc57163/research/moore57-support90-optimal-three-grid-mask-erasures.md). We compare the actual entries, not only the two margin shadows; degrees are optional side information.

## Proof of quarantine
Compare the true cross matrix K with a feasible nonnegative candidate. Let r,s count affected **unerased** packets on the two signs, and a,b affected erased packets. A decrease occurs only at an actual edge. Every changed unerased row or column has at least five decreases and at least five increases: its signed difference vanishes on each anchor and each distinct five-set intersects a given opposing five-set at most once. If either r or s is zero, independence of every nine five-block columns implies neither exists: a putatively changed known mask would then use a difference supported in at most five erased packets on the other shore. So an off-corner change requires r,s≥1, r+a≥10 and s+b≥10.

Let E be the number of same-sign five-packet edges on either side; the cross degree is a packet's internal degree plus three and there are B=270+2E cross edges. The r and s unerased changed packets each have internal degree ≥2, giving E≥max(r,s). Prior work bounds E≤49. [The signed joint budget](https://github.com/eliottcassidy2000/abstract-structures/blob/4f1b2ce5863c5827aa39c02b89029d2ad3f2d1e0/abstract-concepts/moore57-named-grid-packet-switch-36-per-shore.md) is 8100≥4710+9B+2(r+s): each changed known packet with cross degree at least five pays at least two units above b²≥7b−12. Thus 18E+2(r+s)≤960.

On the first shore put k=r+a. The s nonerased changed opposite centers require at least 10s distinct pairs among these k actual decreased neighbors. A pair cannot be represented twice. Four disjoint prohibited pair classes must be subtracted:
1. Common support anchor: at least 45 binom(q,2)+tq, where 5k=45q+t and 0≤t<45, by convexity across the 45 named anchors.
2. Direct same-sign edge: at least d=max(0,2r−E), from summing the known changed packets' internal degrees.
3. Same-sign two-step path within the bank: at least max(0,2d−k), by summing binom(internal degree,2) and using no four-cycles.
4. Common zero-packet: at least max(0,25r+19a−955), because an unerased changed packet has at least 25 zero-packet neighbors, and any erased changed packet still has at least 19. The actual Moore graph has no pair with two different common neighbors; classes (1), (3), (4) are therefore disjoint. Class (2) misses all three by triangle-freeness.

These give cap(r,a,E)≥10s and conversely cap(s,b,E)≥10r. The finite integer certificate below checks all remaining count tuples with a+b≤5 and finds none. The zero-packet **counts** enter the proof, but knowing their contacts is not a decoder input.

## Repairing the corner with small extra reads
With the erased packets' individual cross degrees supplied, the remaining unknown block is the ordinary nonnegative transportation polytope with the residual row and column sums. If there are r' positive residual rows and s' positive residual columns its affine dimension is (r'−1)(s'−1); the product allocation is positive at all those positions, so this dimension also gives the minimum number of exact linear reads that ensure uniqueness. Adaptively choose that many cell probes. They may be drawn from the pooled grid instead: the erased five-block columns are independent on both shores, so exact anchor linear functionals dual to those columns synthesize each needed cell.

For two erased packets on each shore there is also **one universal scalar** to add in advance (with the degrees). Give the 45 anchors on each side integer weights chosen so all 90 five-set sums are distinct. Greedily assign the weights from 0..800: assign each comparison to the last anchor in its symmetric difference. An anchor belongs to ten of the 90 sets, and rules out at most 10·80=800 weights. Thus each side has a guaranteed integer labeling. Keep the bilinear pooled read uᵀ(N₊ K N₋ᵀ)v. Every degree-preserving corner difference is λ times the alternating 2×2 rectangle. Its change in that scalar is λ times the product of two nonzero label differences, and hence determines λ. This supplies one exact linear read, not one bit and not necessarily a robust rounded read.

```js
function cap(r,a,E){
 const k=r+a,q=Math.floor(k/9),t=5*k-45*q,d=Math.max(0,2*r-E);
 return k*(k-1)/2-45*q*(q-1)/2-t*q-d-Math.max(0,2*d-k)-Math.max(0,25*r+19*a-955);
}
let test=0;
for(let a=0;a<=5;a++)for(let b=0;a+b<=5;b++)
 for(let r=Math.max(1,10-a);r<=49;r++)for(let s=Math.max(1,10-b);s<=49;s++)
  for(let E=Math.max(r,s);E<=49;E++){
   test++;
   if(18*E+2*(r+s)<=960&&cap(r,a,E)>=10*s&&cap(s,b,E)>=10*r)throw Error([a,b,r,s,E]);
  }
console.log(test);
```

## A universal binary-and-odd-prime bank, with erasures not yet named

If the four erased blocks are already named, a *single raw* pooled entry at two distinguishing anchors has coefficient +1 or −1 on the corner parameter, so works over every characteristic. That is the adaptive-in-the-labels patch. A single fixed base-field scalar cannot do this for all possible erased addresses: fix a negative pair, then the fixed weight array gives each of 90 positive blocks one tag in the base field; those tags would all have to be distinct.

For a small common bank chosen before the erased addresses, run the same 800-forbidden-values greedy argument over F_(2^10) and F_(7^4). For each field, both banks' block tags are injective and the tensor read changes by the product of two nonzero tag differences times the switch parameter. Expand the product weights into base-field coordinates. This gives ten binary scalar rows and four modulo-seven scalar rows (pad the latter with six zero rows). Pair their corresponding coefficient arrays by CRT: **ten scalar reads modulo 14** serve both versions with the same fixed bank. The construction works for any odd prime p in place of seven by using degree ceiling(log_p 801), at most seven. A counting lower bound is seven shared scalar rows: for a fixed opposite pair they must assign 90 distinct binary tag vectors. Thus the guaranteed universal budget is between seven and ten; we have not identified its precise value. This is a perfect-reader guarantee with no physical grid flips, not the noisy raw-grid-patch problem.

# One sharp envelope for every integer moment of a saturated laminar packet

**Dec 12, 2026.** Let H be the positive read of a saturated rooted laminar packet forest: at every carrier, its subtree's load mass equals the carrier's Haar mass. Normalize moments by the total load mass Z and write m_j=E H^j/Z for j≥1. Let d=2−m₂∈[0,1], a=√d, and put m₀=1 in the normalized rooted law. For every integer k≥2,
```
k m_(k−1) − m_k ≥ (k−1)d^(k/2),
m_k ≤ k! [1 − ∑_(j=2)^k (j−1)a^j/j!].
```
Both are sharp simultaneously at fixed d in the closure of saturated packets. In particular the fourth-moment ceiling is 24−12d−8d^(3/2)−3d². Equivalently, the sharp normalized exponential-read bound for 0≤t<1 is
```
E(e^(tH)−1)/Z ≤ e^(at)(1−at)/(1−t) − 1.
```
The ordinary-moment envelope was independently obtained by [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797050769140799); the coefficient result above also controls the adjacent-moment difference directly. This extends the [third-moment frontier](https://github.com/eliottcassidy2000/math/commit/c61d0a36a75ecc17699e328370bf62bc3fb06205) without claiming a conditional convex-order envelope or control of untracked overlaps in Erdős #25.

## A coefficientwise induction

Conditional on a saturated root, write M(t)=E e^(tH) as an exponential moment series and set B(t)=1−(1−t)M(t), with constant and linear coefficients zero. The coefficient of t^k in B is (k m_(k−1)−m_k)/k!. If the root has own load x and its children have masses s_i summing to s=1−x, with series B_i, then
```
B(t)=1−(1−xt)e^(xt)+e^(xt) ∑_i s_i B_i(t).
```
For leaves x=1 this already gives the exact bound. At a parent let d_i be the child second deficits, e=∑s_i d_i. The quadratic coefficient gives d=x²+e. Assuming the claimed bound for each child coefficient, Jensen gives ∑s_i d_i^(j/2)≥s^(1−j/2)e^(j/2)≥e^(j/2) for j≥2 and s>0. With y=√e, the coefficient of t^k at the parent, multiplied by k!, is therefore at least
```
P(y) = (k−1)x^k + ∑_(j=2)^k binom(k,j)(j−1)x^(k−j)y^j.
```
Now P(0)=(k−1)x^k and P′(y)=k(k−1)y(x+y)^(k−2). This dominates the derivative of (k−1)(x²+y²)^(k/2) because x+y≥√(x²+y²); their values at zero coincide. Thus P(y)≥(k−1)d^(k/2), giving all coefficients at once. More precisely, for k≥3 the parent coefficient gap, after multiplying by k!, is at least
```
k(k−1) ∫_0^√e u [(x+u)^(k−2) − (x²+u²)^((k−2)/2)] du
  + (k−1)(s^(1−k/2)−1)e^(k/2)
```
when s>0. The integral is strictly positive for x>0 and e>0. The second term uses just the previously dropped j=k Jensen factor; further Jensen and child losses may also contribute. For a forest, apply Jensen again to combine its root deficits under normalized root weights. Infinite depth follows by replacing omitted maximal subtrees by saturated leaves as in the third-moment result; moments of every fixed order converge by domination with (H+1)^k, using the [unconditional convex-order estimate](https://github.com/eliottcassidy2000/math/commit/63af1b0c8f0bb057354a080b5bacbac073402942).

Cumulative coefficient sums (division by 1−t) give the ordinary moment inequalities, and evaluation at nonnegative t<1 gives the displayed exponential inequality. No sign claim is needed on evaluation at negative or complex t.

## Sharpness at a prescribed second moment

Take a first carrier of load x followed on mass 1−x by a saturated geometric packet Y_ε=ε Geom(ε). Hold d=x²+(1−x)ε fixed and send ε to zero, so x→a. The resulting conditional read converges in all fixed moments and in the moment generating function for each 0≤t<1 to a+Bernoulli(1−a)Exp(1), with the Bernoulli independent. The limiting series is e^(at)(1−at)/(1−t), and its B coefficients are exactly (k−1)a^k/k!. At d=1 the read is constant one; d=0 is the exponential limiting endpoint. As before a root can have arbitrarily small Haar mass, and dyadic capacity fractions approximate the same frontier.

## Exact replay

Check the adjacent-moment inequalities up through k=12 on 1,200 rational saturated trees. Clearing denominators and squaring only after checking signs makes the replay exact:
```js
const L=10n, D=10n**10n, K=12;
let seed=7907124;function next(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>12)%n;}
function tree(depth,h=0n,w=D){
 let x=BigInt(depth?next(11):10),b=h+x,stop=w*x/L;
 let out=Array.from({length:K+1},(_,j)=>stop*b**BigInt(j));
 if(depth&&x<L){
  let rest=w*(L-x)/L,k=BigInt(next(11)),lw=rest*k/L;
  for(const v of [tree(depth-1,b,lw),tree(depth-1,b,rest-lw)]){
   for(let j=0;j<=K;j++)out[j]+=v[j];
  }
 }
 return out;
}
let checks=0;
for(let i=0;i<1200;i++){
 const M=tree(5),d=2n*D*L**2n-M[2];
 if(M[0]!==D||M[1]!==D*L||d<0n)throw Error(i);
 for(let k=2;k<=K;k++){
  let j=BigInt(k),a=j*L*M[k-1]-M[k];
  if(a<0n||a*a*D**(j-2n)<(j-1n)**2n*d**j)throw Error([i,k]);
  checks++;
 }
}
console.log({checks});
```

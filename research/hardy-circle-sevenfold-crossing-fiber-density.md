# How many sevenfold chord fibers actually straddle the circle?

The [one-bit pairing repair](https://github.com/eliottcassidy2000/math/blob/20f620f9b2db96d87354e7e4f7f29f682cc9d36b/research/hardy-circle-chord-crt-pairing-bit-not-carry-parity.md) exhibited two points on opposite sides in one residue fiber. Here is the exact all-fiber count and its asymptotic. Take an odd prime p>7, M=7p=4R±1, and the strict positive folded chord chart 0<y<x<R, x+y>R. The observer keeps S=x+y and the **oriented** product residue r=xy mod M. Count a fiber once if it contains a point in x²+y²≤R² and one outside.

**Exact parametrization.** Every fiber that straddles the circle is specified uniquely by integers a,S as follows:
```
a > 0, a ≡ 0 mod 7, p+a < R;
R < S < 2R−p−a, S ≡ p+a mod 2;
S²+(p−a)² ≤ 2R² < S²+(p+a)².
```
The two folded points have difference coordinates x−y equal to p−a and p+a. Conversely these conditions produce such a fiber, with product difference a·p.

To prove exhaustiveness, let v₁<v₂ be the difference coordinates of the two putative points. Their product difference is ab, for a=(v₂−v₁)/2 and b=(v₁+v₂)/2. Both are positive integers. Since v₂<R, a<R/2<p and b<R<2p. The prime p must divide b, so b=p, and 7 must divide a. The box and circle tests now give exactly the inequalities displayed. There are never three points in one folded fiber: each prime sees at most two unordered roots and CRT has only two possible pairings. This is why counting pairs counts actual ambiguous fibers with multiplicity one.

## Quantitative loss

Put β=4/7, F(t)=√(2−t²). The number is κR²+O(R), with
```
κ = (1/14) ∫₀^(1−β) [min(2−β−u, F(β−u)) − F(β+u)] du
  = 0.0010089390398…
```
Indeed for a given a the admissible integer layers have spacing two. Their count is half the length of the allowed S-interval, with O(1) rounding error. Write u=a/R and replace p/R by β with O(1/R) error in the normalized lengths; F has bounded derivative on the arguments here. The a-spacing is seven, so bounded-variation Riemann summation gives the factor 1/14 and overall error O(R). The interval length is nonnegative: both candidate upper endpoints exceed its lower endpoint since (2−z)²−(2−z²)=2(1−z)² for z=β+u. The upper endpoint changes at u=1−2√10/7. This also gives an elementary closed form using the antiderivative (t/2)√(2−t²)+arcsin(t/√2).

Thus about 0.7070% of the actual inside strict-octant cap points have an outside partner with the same two reads, since that cap has area ((π−2)/8)R² and O(R) lattice error. At M=5789 the exact number is **2075**. At prime M the number is always zero. This is a page-level counting discrepancy between two observers, not a Gauss error improvement, Collatz frequency, or a theorem about Hamilton path counts.

```js
function count(p){
 const R=Math.round(7*p/4);let n=0;
 for(let a=7;p+a<R;a+=7)
  for(let S=R+1;S+p+a<2*R;S++)
   if(!((S-p-a)&1)&&S*S+(p-a)**2<=2*R*R&&S*S+(p+a)**2>2*R*R)++n;
 return n;
}
if([53,97,827,2003,5003].map(count).join()!=="6,25,2075,12312,77116")throw Error("count");
```

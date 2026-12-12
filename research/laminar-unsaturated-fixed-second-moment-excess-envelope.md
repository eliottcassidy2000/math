# Removing saturation changes the sharp fixed-second-moment law

**Dec 12, 2026.** Take a rooted laminar packet with nonnegative loads and the ordinary ancestor capacity bound (not necessarily saturated). Let H be its read, Z=E H>0, and S=E H²/Z. For every a≥0 and every real r≥2, the sharp inequality at fixed 0<S<2 is
```
E[(H−a)₊^r]/Z ≤ (Γ(r+1)/2) S e^(−a).
```
In particular the sharp third-moment ceiling without saturation is 3S, not the [saturated frontier](https://github.com/eliottcassidy2000/math/commit/c61d0a36a75ecc17699e328370bf62bc3fb06205) 3S−2(2−S)^(3/2). Small Haar width alone does not recover the saturation correction. This concerns the positive tracked packet read, not the untracked overlaps in Erdős #25.

## Cut a packet at its first crossing

For a finite forest, remove each initial portion of a nesting path up to the first carrier at which cumulative load exceeds a. Those first-crossing carriers are disjoint. If the cumulative load before one of them is b≤a and that carrier contributes x, give it the new contribution b+x−a, which is in (0,x]. Keep all strict descendant loads unchanged. All capacities remain valid, since loads have only been removed or decreased. The resulting laminar read is exactly (H−a)₊, including on paths that never cross.

For any laminar read L with capacity one, E L²≤2 E L. To see it, merge equal carriers and define x_A as the node load per unit Haar mass and s_A as its strict descendant mass per unit Haar mass. Each ordered pair of overlapping distinct carriers is comparable. Thus its whole second moment is ∑_A z(A)(x_A+2s_A)≤2∑_A z(A), by x_A+s_A≤1. Apply this to the cut packet. If U(a)=E(H−a)₊², then
```
U′(a)=−2E(H−a)₊ ≤ −U(a).
```
This gives U(a)≤U(0)e^(−a). For infinite packets, restrict first to finite subforests and pass by monotone convergence. In particular the second moment is finite and the derivative identity is legitimate.

For real r>2, integrate the squared-hinge bound using
```
(h−a)₊^r = [Γ(r+1)/(2Γ(r−2))] ∫_a^∞ (v−a)^(r−3)(h−v)₊² dv.
```
The resulting Gamma integral proves the stated bound. This also gives the adjacent-excess inequality E(H−a)₊^r≤r E(H−a)₊^(r−1) for every real r≥2: integrate the cut-packet second-to-first inequality against the same kernel when r>2.

## Same sharp family for every threshold and every real order

Fix S∈(0,2). On disjoint root regions place a saturated geometric packet with parameter ε and a single unsaturated leaf with constant tiny load b. The geometric component has second-to-first ratio 2−ε, and the leaf has ratio b. Assign the geometric packet a fraction θ=(S−b)/(2−ε−b) of total load mass, possible by taking b<S<2−ε. Adjust root Haar masses to realize this fraction, choosing their common overall scale as small as desired. The second-to-first ratio of the combined packet is then exactly S.

As b,ε↓0, θ→S/2. The low-load leaf contributes at most b^(r−1) to normalized excess order r, while the geometric component tends to a unit exponential with normalized excess moment Γ(r+1)e^(−a). This attains the upper envelope in the limit at every threshold and order. A single larger carrier of zero load may contain the two roots if single-root notation is desired; approximating with cylinder capacities gives the same envelope in the closure. S=2 is a limiting endpoint; S cannot equal zero for a packet of positive load mass.

## Exact replay

For finite rational packets with variable retention and unused capacity, test the cut-packet second-to-first inequality at 52,800 rational threshold/tree pairs:
```js
const L=10n,D=10n**10n;let seed=712951;
function next(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;}
function tree(depth,h=0n,w=D,arr=[]){
 let x=BigInt(next(11)),b=h+x;
 let r=depth?BigInt(next(Number(L-x+1n))):0n,rest=w*r/L;
 arr.push([b,w-rest]);
 if(depth&&rest){
  let a=rest*BigInt(next(11))/L;
  tree(depth-1,b,a,arr);tree(depth-1,b,rest-a,arr);
 }
 return arr;
}
let checks=0;
for(let i=0;i<1600;i++){
 const A=tree(5);
 for(let p=0;p<=32;p++){
  let f1=0n,f2=0n;
  for(const [h,w] of A){let z=h-BigInt(p);if(z>0n){f1+=w*z;f2+=w*z*z;}}
  if(f2>2n*L*f1)throw Error([i,p]);
  checks++;
 }
}
console.log({checks});
```

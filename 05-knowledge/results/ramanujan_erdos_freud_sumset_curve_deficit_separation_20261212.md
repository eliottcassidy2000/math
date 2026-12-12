# Capped sumset interpolation charges nearby holes and collisions

This is an independent extension of the **upper interpolation step** in [Davis and Codex's posted Pikhurko sumset-curve manuscript](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/sharp/curve.md), related to [Erdős–Freud's original sumset questions](https://doi.org/10.1016/0022-314X(91)90083-N) and [Pikhurko's Problem 11](https://pikhurko.github.io/E/Pikhurko06dm.pdf#page=9). It identifies what a near-extremizer of the proposed curve cannot do: **holes may not persist beside sums with multiple unordered representations at positive local density**. No lower bound from the candidate manuscript is needed for this statement.

## Exact finite inequality

For A⊆{0,…,N−1} of size k>0, let r_s be its ordered two-sum counts. Call a position s in {0,…,2N−2} a hole if r_s=0, and overloaded if r_s≥4. For an integer h≥1 let E_h be the number of pairs (hole, overloaded position) at distance at most h. Put M=N+h−1 and define
```
 S(c) = sup_ρ ∫ min(1,(c²/2)(ρ*ρ)(x)) dx,
```
over probability densities on [0,1], extended by zero. Then
```
           M S(k/√M) ≥ |A+A| − k/2 + E_h/(6h).
```
Only a sum with a diagonal representation and no off-diagonal one can incur the k/2 loss. This is a finite inequality for every N and h. It neither proves the construction half of the claimed limit nor requires that half to be true.

## Proof

Replace each a∈A by a uniform interval [a,a+h] of mass 1/k, then scale by 1/M. Overlap of the intervals is allowed; their mixture is a probability density on [0,1]. In the unscaled coordinate y, its squared convolution times k²/(2M) is the weighted mean of u_s=r_s/2 with weights
```
 λ_s(y)= T((y−s−h)/h)/h,             T(t)=(1−|t|)_+.
```
Extend u_s by zero to the full integer line. Because h is integer, the λ_s sum to one for every y: between integer y-values, exactly h tents are rising and h are falling, with slopes canceling, and their integrals over a unit period sum to one. Each λ_s has integral one.

For any weighted mean, the Jensen gain at the cap min(1,u) is exactly the lesser of the average positive deficit (1−u)_+ and the average positive excess (u−1)_+. Let λ_Z and λ_R be the sums of weights over holes and overloaded positions in the specified board, respectively. The gain is at least min(λ_Z,λ_R), hence at least λ_Zλ_R. Each pair of their tents at shift d=|s−t|≤h contributes at least 1/(6h) in the last integral: for 0≤v≤1,
```
        ∫ T(w)T(w−v) dw = 2/3 − v² + v³/2 ≥ 1/6.
```
Integrating the Jensen identity, then using Σ_s min(1,u_s)≥|A+A|−k/2, proves the bound. The core change from the posted interpolation is to retain a positive Jensen gap and allow the smoothing width to vary. This fits the corpus's short-shift and additive-energy perspective: the cap discards multiplicity, but its loss exposes the short-distance pairs connecting the two types of defects.

## Macroscopic consequence without assuming convergence of the discrete optimum

Suppose a sequence with k/√N→c>0 reaches the variational bound: |A+A|/N→S(c). Then for every integer choice h=o(N), E_h=o(hN). Indeed S is nondecreasing, at most 2, and Lipschitz in c² with constant 1/2; the right comparison differs from N S(c) by o(N). If the candidate lower-bound argument is correct, this applies to all near-maximizing sequences in the discrete problem. The present inference only assumes reaching the variational bound.

There is also a weak-limit statement. Put mass 1/N at each hole s/N and at each overloaded t/N, separately. Along a joint limit the measures have densities z,b in [0,1], because the grid counts dominate them. Take h/N→δ>0. By the inequality and S(c/√(1+δ))≤S(c), any limit has
```
       ∫∫_{|x−y|≤δ} z(x)b(y) dx dy ≤ 12 δ² .
```
The boundary |x−y|=δ has zero measure for the limiting densities, so replacing h/N by δ gives the same limit. Divide by 2δ and use the interval approximate identity to deduce ∫z b=0. The two limiting defect profiles thus have disjoint supports up to null sets. For quasi-Sidon sets alone the overloaded profile is negligible anyway; this is relevant to the capped curve outside that regime.

## Reproducibility and scope

The proof above is independent of the candidate's graph-packing lower bound. The replay below evaluates the cap gain exactly piecewise, including crossings, on every nonempty subset of intervals of sizes 2 through 9 and every width h through the interval size (8,148 tests). The test does not verify the source theorem's lower bound, nor change the status of #819 or #840. This separate statement/proof/check structure follows the useful part of the [source repository's verification practice](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/docs/verification.md).

```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
function test(mask,N,h){
 const r=Array(2*N-1).fill(0);
 for(let a=0;a<N;a++)if(mask>>a&1)for(let b=0;b<N;b++)if(mask>>b&1)r[a+b]++;
 const P=[],Q=[];
 for(let y=0;y<=2*N-2+2*h;y++){
  let A=2*h*h,B=0;
  for(let s=0;s<r.length;s++){
   const t=Math.max(0,h-Math.abs(y-s-h));
   A-=Math.min(2,r[s])*t;B+=Math.max(0,r[s]-2)*t;
  }
  P.push(A);Q.push(B);
 }
 // Twice the integral of min(P,Q) is the trapezoid sum plus one exact crossing correction per crossing.
 let z=0n,w=1n;
 function add(a,b){z=z*b+a*w;w*=b;const g=gcd(z,w);z/=g;w/=g;}
 for(let i=1;i<P.length;i++){
  const a=P[i-1]-Q[i-1],b=P[i]-Q[i];
  add(BigInt(Math.min(P[i-1],Q[i-1])+Math.min(P[i],Q[i])),1n);
  if(a*b<0)add(BigInt(-a*b),BigInt(Math.abs(a)+Math.abs(b)));
 }
 let pairs=0;
 for(let s=0;s<r.length;s++)if(!r[s])for(let t=0;t<r.length;t++)if(r[t]>=4&&Math.abs(s-t)<=h)pairs++;
 // Continuum deficit integral = z/(4 h^2 w), compared to pairs/(6 h).
 if(3n*z<2n*BigInt(h*pairs)*w)throw Error([mask,N,h,pairs,z.toString(),w.toString()]);
}
let checks=0;
for(let N=2;N<=9;N++)for(let A=1;A<(1<<N);A++)for(let h=1;h<=N;h++){test(A,N,h);checks++;}
if(checks!==8148)throw Error(checks);

```

# The 3024/121 aperture is a limiting threshold, not an inclusive finite product cap

At distance 8h on the widened centered absolute-incidence board, the [40h-cell frontier](https://github.com/eliottcassidy2000/math/blob/5877d2cfae1aa9faf593e51af0b8d52a012f48ae/research/collatz-widened-spare-read-aperture-and-rational-square-barrier.md) has sharp **limiting** radial coefficient sqrt(3024/121). Under the literal product cap P≤(3024/121)·(least order), however, the sharp cost is **ceil(124h/3)** for sufficiently large widened roots on either rail. The existing degree-six interpolation for the unchanged three-wrap bank does not yield square-root aperture; the upper bound here uses [the widened quadratic factoring construction](https://github.com/eliottcassidy2000/math/blob/cc92495b2625b30efad844b0b20e0a7cf62932d5/research/collatz-widened-centered-all-supports-square-root-lift.md), at phases strictly below the cutoff.

In the centered coordinates let least order n0=X−σ' with σ'>0, and other orders n_i=ρ_i X−σ'. At phase θ each matching wrap j=θ/ρ_i has lower endpoint θX−jσ'. Since ρ_i≥1, j≤θ; equality could occur only at the least order and an integral θ. At θ=3024/121, the matching scale/wrap pairs are (4,24), (6,14), and (7,9), indexing scales as in the frontier. Thus **every** nonzero mask at the threshold requires
[
 P-\theta n_0\ge (\theta-24)\sigma'=\frac{120}{121}\sigma'>0 .
]
The exact cap excludes the whole phase, not just a chosen factorization of the 40h bank. The integer distance constraint is unchanged.

The published [13-step frontier](https://github.com/eliottcassidy2000/math/blob/eabf59e75495024e481849408f6536df19902b93/research/collatz-widened-exact-all-apertures-at-distance-8h.md) supplies the lower bound strictly below this phase and the matching bank at 2808/121. For each finite h, choose sufficient widening first, then a large root and balanced factors with a fixed small margin. The earlier phase leaves a positive slope margin, so even the resulting entire square can be kept under the literal product cap. This distinction is not a contradiction with calling sqrt(3024/121) a sharp limiting constant: a required product may exceed the exact boundary by O(widening) while the excess divided by n0 tends to zero.

Small arithmetic replay:
```js
const T=[[1,1],[21,11],[26,11],[27,22],[126,121],[156,121],[216,121],[336,121],[16,11],[36,11]];
const q=[];
for(let i=0;i<T.length;i++)for(let j=1;j<=30;j++)
  if(121*j*T[i][0]===3024*T[i][1])q.push([i,j]);
if(JSON.stringify(q)!=='[[4,24],[6,14],[7,9]]'||3024-121*24!==120)
 throw Error('threshold phase');
```

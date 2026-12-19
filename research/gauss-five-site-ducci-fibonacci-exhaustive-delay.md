# The Fibonacci ladder exhausts all five-site delays of at least two

This upgrades [Paley's Fibonacci family](https://github.com/eliottcassidy2000/math/commit/30eb4fc0e5a263c4b411d9a5c19adeb260f5f6ac) to the whole five-site circle. A strict peak is an entry strictly larger than both cyclic neighbors. Let D be the consecutive absolute-difference map. For every nonconstant real five-site tape, if neither the initial row nor its first difference has a strict peak, then after subtracting the minimum and rotating, the tape is
```
(0,a,b,b,a),  b>0,  b/2≤a≤b.
```
Conversely every such tape passes those two rows.

**Proof.** Normalize the minimum to 0 at site 0. In a peak-free nonconstant row, the maximum b>0 occurs on an adjacent pair. The pair may be taken to start at site 1 or 2, using reflection for site 3. In the first case the row is (0,b,b,c,d). The first difference starts (b,0,…,d), so its initial b is a strict peak unless d=b. In that case the original d would be a strict peak unless c=b. The row (0,b,b,b,b) belongs to the second case anyway. Now the row is (0,a,b,b,c) and its first difference is (a,b−a,0,b−c,c). Avoiding a strict peak beside the zero requires a,c≥b/2. At the wraparound, if a>c then a>b/2 and a exceeds both c and b−a, giving a peak; if c>a the reflected argument applies. Thus a=c. Direct substitution proves the converse. Reflection of the final normalized shape is a rotation, so no extra reflection factor remains.

## Exact delay and inventory

For an ordered pair 0≤a≤b, the next row follows (a,b)↦(b−a,a) up to rotation, and a wrong ordering a>b gives an immediate peak. Let L(u,v)=(v,u+v) be the inverse, and use F₁=F₂=1. For d≥2 a nonconstant tape first peaks at row d **or later** iff its normalized pair is
```
(a,b)=L^(d−1)(u,v),  0≤u≤v, v>0.
```
Indeed at row d−1 the pair must be ordered; conversely inverse iteration preserves order. In integers write u=e, v=e+f with e,f≥0 not both zero. The normalized height is
```
b = F_(d+1)e + F_d f.
```
This proves that F_d is the smallest possible height range among *all* such five-site integer tapes, not just a chosen family. The unique minimizer up to shift of all heights and rotation is the Fibonacci pair (F_(d−1),F_d).

More explicitly, let N_d(H) count the indexed nonconstant tapes with all heights in {0,…,H} and no peak through row d−1. Every admissible (e,f) gives five rotations (the minimum is unique) and H+1−b translations. Therefore
```
Σ_(H≥0) N_d(H) z^H
 = 5/(1−z)^2 · [1/((1−z^F_d)(1−z^F_(d+1))) − 1].
```
The H+1 constant tapes are separate and never peak. As a finite check, enumerating all normalized starts (0,x₁,x₂,x₃,x₄) with entries through 22 gives no non-Fibonacci-shape row surviving depth one. The proof applies to all caps and real tapes; indexing and the generating function use integer heights.

The only nonconstant real tapes that avoid a strict peak forever are the golden-ratio tape from the original family and its rotations, translates, and positive rescalings: by the classification their normalized pair lies in the ordered cone forever, whose intersection under inverse iteration L is exactly its positive eigenray (the second eigenvalue has strictly smaller magnitude for L, and the direction ratios squeeze via the Fibonacci power formula). This is a finite-circumference synthetic fold result, not a bound for the consecutive-prime triangle.

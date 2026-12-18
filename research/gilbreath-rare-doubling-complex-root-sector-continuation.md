# The actual rare-doubling pole continues in sectors, with flat derivatives

The [sector estimate](./gilbreath-rare-doubling-defect-sector-and-derivatives.md) bounds the lacunary denominator at the nominal root. The **actual dominant real branch** extends holomorphically to every sufficiently small closed subsector of |arg p|<π/2, and its difference from 1−p/2, including each fixed derivative, has the same quadratic-log upper bound. One also obtains a signed conversion from the nominal defect to the true rate error, without assuming the sign of the defect.

Use β=p/(1−p), y=1−β/w and the [lacunary denominator](./gilbreath-biased-prefix-flat-rare-doubling-rate.md)
```
 F(w,β)=1+Σ_(k≥1) Π_(h=1)^k [−β y^(j_h+1)/(1−y^j_h)],   j_h=2^h−1.
```
For β in any fixed closed sector strictly inside the right half-plane, take a fixed small complex disk around w=2. Its radius can be chosen so Re(β/w)≥c|β| throughout. For small β this gives |y|<1 and 1−|y| comparable to |1−y|. Each factor is −w/j_h times a uniformly bounded factor: for r=|y|,
```
 | j(1−y)y^(j+1)/(1−y^j) |
 ≤ (|1−y|/(1−r)) · [j(1−r)r^(j+1)/(1−r^j)]
 ≤ C.
```
This gives uniform convergence to P(w)=Π_(h≥1)(1−w/2^h) by domination with C^k/Πj_h. The convergence is O(|β|): the deviation of the bracket from 1 is O(j|β|) when j|β| is small by geometric-sum expansion, and the same bound follows from boundedness for larger j. Telescoping factor products costs at most O(C^k 2^k |β|), still summable against Πj_h. By Cauchy's estimate in the w disk the same error holds for any fixed number of w derivatives on a smaller disk.

## Rouché and the exact conversion of the defect

The function P has one simple zero in this disk, at 2. Rouché and the implicit function theorem give a unique simple holomorphic root w_*(β) near 2 on the punctured sector, which is the recorded real pole for small positive p. The nominal root coordinate is w₀=2+β, equivalently w₀=2e^s with s=log(1+β/2), so F(w₀,β)=F_nom(s). The derivative F_w is uniformly close to P'(2) near the two roots, and on their short segment gives
```
w_*−w₀ = −F_nom(s)/P'(2) · [1+O(|β|)].
```
For example this follows first from a uniform nonzero secant limit, giving |w_*−w₀|≪|F_nom|, and then from the O(|β|) derivative estimate and w₀=2+β. The identity is exact at zeros of the defect.

Finally λ=(1−p)/(1−β/w), whose w derivative near the nominal w is −β/4 · [1+O(|β|)]. Thus
```
 λ(p)−(1−p/2) = β F_nom(s)/(4P'(2)) · [1+O(|β|)] .
```
On the positive real axis P'(2)<0, so the rate error has the opposite sign to the nominal defect whenever nonzero. The formula is not a sign theorem for F_nom, nor a matching lower bound.

Since s,β and p are comparable in magnitude and map smaller sectors into slightly larger sectors, the [nominal deviation estimate](./gilbreath-rare-doubling-defect-sector-and-derivatives.md) now applies to the true λ−λ₀. Cauchy disks of radius comparable to |p| inside a larger sector give the same leading exponent −log²(1/|p|)/(2 log 2) for every fixed derivative, with an O(log(1/|p|)) loss. This concerns the continued branch near the nominal root, not an ordering of all poles at complex p or a claim about actual prime inputs.

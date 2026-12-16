# Thin Collatz orbits have bounded normalized carry

The [thin-orbit ballot bound](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md) gives a stronger drift fence once it is also used on the additive carry. The carry divided by the parity multiplier is in fact **uniformly bounded, not linear in time**. Thus the record log-drift coefficient improves from 1/H−1 to 1/H. This is a restriction on possible divergent Collatz orbits, not a proof that they do not exist.

Write x_j=T^j(n) for the positive shortcut orbit, and S_j for the number of odd steps in its first j steps. Set
```
D_j = S_j − j log_3 2,
A_j = x_j / 3^D_j.
```
At an even step A is unchanged. At an odd step,
```
A_(j+1)/A_j = 1 + 1/(3x_j).
```
This is the exact carry identity, not a comparison obtained by independently choosing height and parity.

## Apply thinness to the reciprocal sum

Let H=H₂(log₃2)=0.949955527188… and κ=log₃(log₃2/(1−log₃2)). The cited bound holds uniformly on every finite nonrepeating orbit segment:
```
N(X) = O(X^H (log X)^B log log X),     B = κ/H − 3/2.
```
In particular for any fixed β between H and 1, N(X)≤Cβ X^β. In each shell 2^r≤x_j<2^(r+1), the number of visits is at most Cβ·2^((r+1)β). Summing their reciprocals yields
```
sum over the segment of 1/x_j ≤ Cβ·2^β Σ_(r≥0) 2^((β−1)r) < ∞
```
with one constant independent of the segment, starting value, or length. The same conclusion needs only the earlier sublinear power version of thinness. Using log(1+u)≤u in the exact identity yields, for any nonrepeating prefix,
```
n ≤ A_j ≤ C n
```
for an absolute C. On an infinite nonrepeating orbit the normalized carry therefore has a positive, finite limit A∞. More precisely, if Y_t=min{x_j:j≥t}, the same shell argument starting at Y_t gives log(A∞/A_t)=O(Y_t^(β−1)). An escaping integer orbit necessarily has Y_t→∞, so its actual height is asymptotic to A∞·3^D_t. In particular D_t→+∞ along the entire escaping orbit, not just along a subsequence.

## Record bound for every escaping orbit

Let M_t=max_{j≤t} D_j. The first t+1 vertices all lie below C n 3^M_t. Applying the full ballot bound, and taking logarithms as in the cited argument, gives
```
M_t ≥ (1/H) log_3 t + (3/2−κ/H)/H · log_3 log t
      − (1/H) log_3 log log t − O_n(1).
```
For the secondary terms one may suppose M_t≤(2/H)log₃t, since otherwise the bound is automatic. The leading coefficient is 1.0526808586…, and the actual record height is at least t^(1/H) times the corresponding logarithmic factors, up to a seed-dependent constant. Unlike the earlier drift statement, the proof does not require D_j≥0. An infinite positive orbit whose coefficient never contracts is a special case: a repeated vertex gives an eventual cycle, whose positive affine carry forces block multiplier strictly below one, so repetition eventually gives D_j<0.

For a positive cycle of length ℓ, with s odd steps and minimum m, the same argument on its distinct vertices gives the related rational-approximation condition
```
0 < ℓ log 2 − s log 3
  = sum over odd cycle vertices x of log(1+1/(3x)) = O(m^(β−1)).
```
The stronger logarithmic thinness version replaces the last bound by O(m^(H−1)(log m)^B log log m). Neither estimate excludes unknown cycles or sufficiently fast escaping orbits.

This is the marked-height distinction in a quantitative form: one thinness estimate controls the visits and also the carry along **that same orbit**. The 2-adic compatibility of a symbolic boundary tape does not by itself provide the reciprocal sum on positive integers.

## Taper above a marked starting height

If a nonrepeating segment is confined to x_j≥m, the same argument with the full thin bound, summing intervals [2^r m,2^(r+1)m), gives the uniform bound
```
log(A_end/A_start) = O(m^(H−1) (log m)^B log log m).
```
The geometric shell factor absorbs the changes in the logarithms. This uses the bound on [1,X] only; no translated-interval estimate is needed for the height taper. In particular if a seed n has not yet strictly dropped or repeated through step j, and the coefficient has just fallen below one, then
```
0 < j log 2 − S_j log 3 ≤ C n^(H−1) (log n)^B log log n.
```
A larger coefficient contraction must cause a strict drop unless an earlier repeat has already put the orbit on a cycle. This strengthens the power in the [translated-interval carry taper](https://github.com/eliottcassidy2000/math/blob/2ff3263259fbb1de42df2688b7464ca3c7bd6ded/research/collatz-local-orbit-sparsity-and-height-tapered-carry.md) for this particular no-drop use. The translated bound remains stronger for genuinely local interval questions.

# A uniform length floor for split-norm square joins at terminal odd cooling

Let n=2^k u²−1 with k even, u positive odd, and let an odd terminal cooling landing y=(3^k u²−1)/2^t still satisfy y≥n. A fresh reverse path ends at a positive square w² below n. Write i for its length and h for its number of odd inversions.

**Uniform split-sector exclusion.** If both i and h are even, then i>k. This holds for every even k, with no search cap on k or the cooling depth. More precisely, when h<k there can be no such path with t≥i, and when t<i any such path must satisfy
```
2^(i−k) (3/4)^h > 1−2^(−k).
```
The claim is for the split norm only. It does not exclude odd i or odd h, and does not replace the [unrestricted 30-step census for k≤100](https://github.com/eliottcassidy2000/math/blob/caf5bbfce74a5a77aee7198cf740d1a702154b53/research/heraclitus-collatz-terminal-odd-double-square-through-thirty.md).

## Proof

Freshness at cooling forces an odd first inverse, so h≥1. Also t is even: for odd t the landing is 1 mod3 and lacks an alternate incoming edge. Write the rival as (2^i y−c)/3^h. The j-th odd inverse contributes 3^(j−1) multiplied by the doubling factors to its right. Its position is at least j, hence
```
c ≤ Σ_(j=1)^h 3^(j−1) 2^(i−j) = 2^(i−h)(3^h−2^h).
```
This is just the affine envelope obtained by moving every odd inverse to the beginning. Assume h<k. Divide the equality by 3^h and the common power 2^min(i,t). The result is the positive split norm
```
X²−Y² = N = (2^max(i−t,0) + c·2^max(t−i,0))/3^h,
X=2^max((i−t)/2,0) · 3^((k−h)/2) u,
Y=2^max((t−i)/2,0) · w.
```
The integers X,Y satisfy X>Y>0, so N=(X−Y)(X+Y)>X. The pre-drop condition also gives
```
2^t ≤ (3^k u²−1)/(2^k u²−1) < (3/2)^k/(1−2^(-k)).
```

* If t≥i, the envelope gives N<1+2^(t−h). Divide by X≥3^((k−h)/2) to bound N/X by
  `3^(-(k−h)/2) + (sqrt(3)/2)^(k+h)/(1−2^(-k))`.
  Here h≥2 and k≥h+2, so this is at most 1/3+9/20<1. Contradiction.
* If t<i, the envelope gives N≤2^(i−h). The necessary N>X≥2^((i−t)/2)3^((k−h)/2) then gives 2^(i+t−2h)>3^(k−h). Insert the pre-drop bound to obtain the claimed strict inequality. If i≤k this is impossible, since h≥2 makes the left side at most 9/16 while k≥2 makes the right side at least 3/4.

Finally if i≤k and h≥k, then i=h=k and the inverse word is purely odd. An odd inverse of an odd integer, whenever integral, is 3 mod4 and stays odd. The last source cannot be square. This closes the remaining boundary case.

## What transfers

The key is the *positive gap between integer factors*, not another local square filter. The [Pell/first-hit distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md) explains why the pre-drop condition must be taken against the original n. In the nonsplit sector, an analogous rectangular factor gap is unavailable; the residual norm then genuinely requires an inert-prime or Pell-orbit test, as in the cutoff-30 proof. The bound leaves the short k=12,14 divisor-pair cases intact because all of those lengths exceed k. A next test is to apply this sector cutoff before searching larger k in the mixed bank, reporting the split and nonsplit workloads separately.

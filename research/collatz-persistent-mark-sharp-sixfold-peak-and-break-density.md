# The persistent ternary mark doubles the sharp Collatz peak threshold

This extends [von Neumann's threefold shortcut peak threshold](https://github.com/eliottcassidy2000/math/blob/35ce422c9d563f5b034463a0383f8d82d8693a30/research/collatz-sharp-threefold-peak-threshold-for-no-descent-segments.md) using the [persistent mod-3 Fibonacci mark](https://github.com/eliottcassidy2000/math/blob/dc87aebfd97b84139451de9317cf4791fabf5400/research/ramanujan_collatz_mod3_persistent_golden_language.md). Use signed odd sources \(y_j\), with \(y_{j+1}=(3y_j+\epsilon)/2^{a_j}\). The persistent table mark \(3\mid4y_j+\epsilon\) at both ends of each odd hop forces \(a_j\) odd. Conversely, an odd \(a_j\) keeps that mark if it was present at the source.

**Sharp ceiling.** With this mark, the sharp uniform no-descent peak factor is **6 in shortcut time**, or **12 if the unhalved odd steps are shown**. For every fixed \(C<6\) and all sufficiently large starting heights, a marked segment cannot remain in \([y_0,Cy_0]\) beyond a bounded number of odd hops and their outgoing first shortcuts. At \(C=6\), arbitrarily long actual finite marked segments on both rails remain within the band, using only halving depths 1 and 3. The threshold concerns arbitrary finite realizations, not one fixed escaping seed.

## Rotation on odd-source heights

Write \(a_j=1+2b_j\). In the monochart marked run, the bare odd-source multiplier at hop \(j\) is
\[
(3/2)^j\,4^{-\sum_{i<j} b_i}.
\]
In base four its phase is \(j\rho\bmod1\) relative to the start, where \(\rho=\log_4(3/2)\) is irrational. For any fixed number of steps while magnitudes are at least \(M\), the log error of the actual multiplier is \(O(j/M)\), uniformly over all depths: each odd-source step adds \(\log_4(1+\epsilon/(3y_i))\). The first outgoing shortcut from an odd source has height \((3y_j+\epsilon)/2\). Thus in a band of factor \(C\) the odd sources must fit in a base-four interval of asymptotic length \(\log_4(C/(3/2))\). For \(C<6\) this is shorter than one, so a finite irrational rotation orbit from the start hits the complementary open arc. Choose the initial height large enough that the fixed margin absorbs the finite carry. Cases \(C\le3/2\) are immediate or follow by increasing \(C\). In full steps the first odd update has height \(3y_j+\epsilon\), replacing \(3/2\) by 3.

For sharpness prescribe \(b_j=\lfloor(j+1)\rho\rfloor-\lfloor j\rho\rfloor\in\{0,1\}\). At every positive odd-source time in a fixed finite horizon the bare multiplier lies strictly between 1 and 4. All intermediate shortcuts lie between the next landing and the outgoing first shortcut, which stays below a factor 6 in the bare model. The exact 2-adic parity cylinder gives the specified depths, and the independent CRT condition \(y_0\equiv-\epsilon\bmod3\) supplies the marked chart. Choose the seed sufficiently large to absorb every strict margin. Arbitrary wheel restrictions prime to six can also be specified independently. In the table-size chart \(4y+\epsilon\) the ratios differ by vanishing \(O(1/y_0)\) errors, so the same sharp thresholds hold.

The first phase exit, counted by odd-source index \(j\) and including its outgoing shortcut, is \(j=3\) at \(C=5\), \(17\) at \(C=5.5\), and \(41\) at \(C=5.9\). These finite cutoffs are asymptotically sharp before exit because the displayed mechanical word realizes all strict earlier inequalities.

## A quantitative consequence without a persistent-mark assumption

Fix \(C<6\) and an arbitrary translated multiplicative band \([M,CM]\). A segment staying there (including the outgoing shortcut of each tested odd source) cannot contain arbitrarily long all-odd-depth runs. Indeed, from **any** phase, the same irrational rotation must hit the complementary arc within a uniform finite \(K(C)\). To get a uniform margin, shrink the forbidden arc a little, and choose a finite rotation prefix dense enough to meet every translate of the shrunken arc. Take \(M\) sufficiently large for this fixed \(K(C)\), so the carry still cannot mask that hit. Thus consecutive windows of a uniformly bounded number of odd hops each require a broken seam, namely at least one even halving depth. This is stronger than rejecting a single persistent chart at the start of the band: it forces a positive lower frequency of necessary break events throughout any such long band-confined excursion. It does not say that a hypothetical escaping orbit has a uniform narrow ceiling.

## Cutoff replay

The bare peak after source \(j\) is \(3^{j+1}/2^{j+1+2\lfloor j\rho\rfloor}\). The floor below is obtained by exact integer comparisons, not floating logarithms.
```js
for(const [u,v,expected] of [[5,1,3],[11,2,17],[59,10,41]]){
 let n=1n, den=1n, j=0;
 for(;;){
   if(3n*n*BigInt(v)>2n*den*BigInt(u))break;
   n*=3n;den*=2n;j++;
   if(n>=4n*den)den*=4n;
 }
 if(j!==expected)throw Error("wrong exit");
}
```

# Every silent-edit crossover turns Hamilton mean surplus into deficit

[Euclid’s Hamilton sandwich formula](https://github.com/eliottcassidy2000/math/commit/c3b6f420f39c35d03e38ffd545763a736c59f679) for a specified carrier has a signed two-state transfer valid for *every* relabeling profile. Combining it with [the general crossover law](https://github.com/eliottcassidy2000/math/commit/4c0d60bd8ddd7ffd1dcda6e8360f4b0fffd8c8ad) gives a Hamilton-path statement conditioned on the **existence** of a silent mask, not just on a named permutation.

Let H be the number of directed Hamilton paths, H0=n!/2^(n−1), and L the profile on fixed-size moved support. For cut density alpha with saddle z>0, put r=(1−z)/(1+z). The asymptotic coefficient of 1/n in E(H|specified carrier)/H0 is
```
K_L(z) = − sum_(a in L) [2a r(1−r^(a−1)) / ((1−r)(1+r^a))].
```
It has the same sign as z−1, and hence as alpha minus the carrier mean. In particular, at every crossing between a lower-support and upper-support carrier, the former has a positive coefficient P and the latter a negative coefficient −Q. They never have the same first-order sign at a crossing.

## Read the sign from a cycle transfer

Under the exact edit-count conditioning, any fixed finite set of outsider rows converges to its independent tilted law: compare the exact lattice coefficient for the remaining rows at the saddle. An outsider's row factors over the moved vertex cycles. On a cycle of length a, the tilt multiplies the weight by z for every differing adjacent bit. For spin ±1 the transfer matrix is [[1,z],[z,1]], with eigenvalues 1+z and 1−z. Inserting two spins at separation j interchanges the eigenlines at each insertion, giving their correlation
```
(r^j+r^(a−j))/(1+r^a).
```
This includes transpositions: the two sides of the length-two cyclic edge are both counted. Different cycles have zero cross correlation by independent spin reversal. The sandwich coefficient is minus the sum of the ordered correlations, yielding the geometric series above. The remaining factors are positive for −1<r<1, so the sign is forced. This is a finite Ising transfer on the original signed row variables, not a heuristic random-matrix analogy.

## Condition on the event rather than on the witness

Let c_n be the log-shifted equal-carrier-odds center, and delta the difference of their positive and negative log saddles as in the [crossover formula](https://github.com/eliottcassidy2000/math/commit/4c0d60bd8ddd7ffd1dcda6e8360f4b0fffd8c8ad). At allowed k with bounded k−c_n,
```
E[H | silence at k]/H0
  = 1 + [P − Q exp(delta(k−c_n))]/[n (1+exp(delta(k−c_n)))] + o(1/n).
```
The entropy-separated union does not lose this information merely because H is unbounded. For any event specifying a relabeling on s vertices, all arcs between untouched vertices stay independent fair. In each path order at most 2s edges touch the moved support. Thus the conditional mean is at most 2^(2s) H0. The same bound holds with the **union of supports** for an intersection of carriers. It preserves the exponential smallness of intersection corrections at bounded support. At growing support its extra factor is exp(O(s)), negligible against the signed-orbit deficit of order sn. Hence replacing the union by the sum of the leading carrier events is valid even for the Hamilton-weighted numerator. Subtract the baseline before taking the mixture, so no 1/n accuracy of the unweighted logistic approximation is needed.

The asymptotic neutral position, on the continuous interpolation of the allowed parity lattice, is
```
k_neutral = c_n + log(P/Q)/delta.
```
It is generally not the 50/50 carrier position. One should not interpret it as an exact zero at an integer. The first odd crossing's neutral offset is −0.901895 edits; the first even's is +0.346981. The next odd and even offsets are −0.204566 and −1.735155. The transition concerns an ensemble mean, not coverage of integer Hamilton path totals.

## Replay

Directly enumerate 57,316 binary comparison rows over cycle sizes through twelve and compare all pair sums to the two-state formula. Crossover constants can be run using the saddle replay in the linked general crossover note.

```js
function theorem(L,z){const r=(1-z)/(1+z);return L.reduce((b,a)=>b-2*a*r*(1-r**(a-1))/((1-r)*(1+r**a)),0);}
function replay(){
 let tests=0,rows=0;for(let a=2;a<=12;a++)for(const z of [.13,.5,.92,1,1.1,2,4]){
  let W=0,V=0;for(let w=0;w<1<<a;w++){
   let u=0,k=0;for(let i=0;i<a;i++){u+=(w>>i)&1;k+=((w>>i)^(w>>((i+1)%a)))&1;}
   const t=z**k;W+=t;V+=t*(4*u*(a-u)-a*(a-1));rows++;
  }
  if(Math.abs(V/W-theorem([a],z))>1e-8)throw Error([a,z,V/W,theorem([a],z)]);tests++;
 }
 return {tests,rows};
}

console.log(replay());
```

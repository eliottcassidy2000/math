# Two omitted characters leave a long leakage frontier

In the [seven-clock mass-two example](https://github.com/eliottcassidy2000/math/blob/5a5453ac73b8fd9a0c248f9d99f37406e81a6b7c/research/arithmetic-tensor-fourier-leakage-seven-clock-orbit-tradeoff.md), omit +1 and −2 from the readings along the doubling orbits on nonzero characters. This extends that calculation to every odd-index-half doubling clock, and shows that **even choosing weights freely cannot recover most of the Pareto frontier**.

Let p be prime, with ord_p(2)=(p−1)/2 odd. Put p=4k+3, m=2k+1 and C(j)=−log cos(πj/p) for 0≤j≤m. A split of mass two has two atoms with unsigned circular separation x in {1,…,m}. The magnitude of its normalized Fourier coefficient at character j is cos(π·||jx||/p), where ||u|| is the least unsigned residue. The two doubling orbits are H and −H, and each contains exactly one representative of each sign pair. Since x is a unit, this remains true after multiplying each orbit by x. The full cost in either orbit is the constant
```
S = sum_{j=1}^m C(j) = m log 2.
```
For the product identity, evaluate 1+X+…+X^(p−1) at X=−1 and pair conjugate primitive roots; this gives ∏_{j=1}^m 2cos(πj/p)=1. Omitting the indicated characters gives the exact pair
```
L(x) = (S−C(x), S−C(min(2x,p−2x))).
```
In the orbit convention, an omitted edge breaks the cycle, so the retained entries can all have nonnegative loss and their sum is the required budget.

**Exact componentwise frontier.** For x≤k, both arguments are strictly smaller than at x=k+1, so those choices are strictly dominated. For k+1≤x≤m, the first argument increases and the second equals p−2x and decreases. All of these choices are nondominated, exactly (p+1)/4 of them. This is also the joint feasibility test: two budget caps are feasible iff at least one of these explicit pairs fits both.

**Failure of every positive weighted scalarization.** On the real interval [k+1,m] each component of L is strictly concave, since C''(j)=(π/p)² sec²(πj/p)>0. Hence every positive weighted sum is strictly concave there and minimizes only at an endpoint. All (p−7)/4 interior choices are unsupported, though each is the unique feasible choice for the cap pair equal to its own L(x). The endpoint x=k+1 is selected when the relative weight w₁/w₂ lies below
```
[C(m)−C(1)]/[C(m)−C(k+1)] ;
```
above it, x=m is selected, and at equality both endpoints tie but no interior point does. In particular equal weights always select x=k+1. At p=23 there are six feasible frontier corners but only two scalar-optimal possibilities; four corners are lost by *all* positive weightings.

The split requirement matters: a single atom of weight two has no leakage. These are finite marked-register results, not a bound for arithmetic transport on actual primes or a claim about the infinitude of primes satisfying the order hypothesis.

## Crosswalk and replay

- [The index-two crown size fence](https://github.com/eliottcassidy2000/math/blob/ac34802eda4ffae8aa613698c59d79a09bee3bd8/research/cauchy-gilbreath-crown-index-two-odd-shore-size-fence.md) uses the same swapping of H and −H under negation, there for binary autocorrelation and here for equating all unmarked cosines.
- [The seven-state Artin clock](https://github.com/eliottcassidy2000/math/blob/311f7bd246d0d6178597beddbc7a24035f7c1ad4/research/artin-seven-state-clock-sharp-first-order-leakage.md) is a different leakage model; the common lesson is to specify which observations are retained before trying to scalarize. [Neményi pressure](https://github.com/eliottcassidy2000/math/blob/311f7bd246d0d6178597beddbc7a24035f7c1ad4/research/nemenyi-pressure-pentagon-realizes-marked-hurwitz-return.md) supplies a second weighted-pressure lens, but weights here lose exact information at every interior corner. The [Chan–Pak midpoint chamber atlas](https://github.com/eliottcassidy2000/math/blob/311f7bd246d0d6178597beddbc7a24035f7c1ad4/05-knowledge/results/chanpak_midpoint_ogg_chambers_20261118/README.md) suggests retaining a named chamber rather than replacing the whole frontier by one number; no transfer to Hamilton paths is asserted.

Since C is increasing, this finite check needs only integers.
```js
for (const p of [7,23,47,71,79,103,167,191,199,239,263,271,311]) {
  const m=(p-1)/2, k=(p-3)/4;
  const a=Array.from({length:m},(_,i)=>[i+1,Math.min(2*(i+1),p-2*(i+1))]);
  const f=a.filter(([x,y])=>!a.some(([u,v])=>u>=x&&v>=y&&(u>x||v>y)));
  if(f.length!==k+1 || f.some(([x,y],i)=>x!==k+1+i||y!==p-2*x)) throw Error(p);
}
```

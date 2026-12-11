# Pollock overlap laws: Rényi dimension jumps from one to zero at order one

For the limiting CRT overlap law of any fixed number r≥2 of Pollock translates, every order 0<q<1 has grid Rényi dimension 1, and every q>1 has grid Rényi dimension 0. The two statements hold as limits at **all** fine scales, not just along the sparse sequences used for Hausdorff and packing dimension. At q=1, the normalized Shannon entropy stays bounded away from both 0 and 1; this note does not show it converges. Nothing here concerns the finite Pollock charts or ordinary prime gaps.

Let X be the log product after subtracting the disjoint baseline. Write h=e^(-T), Q_h=floor(X/h), μ_h its cell law, and
```
H_q(μ_h) = log(sum_I μ_h(I)^q)/(1−q),     q>0, q≠1.
J_h = −log μ_h(Q_h)/T.
A = (5/3) binom(r,2),    η = (1/2) binom(r,2).
```
The same results hold for the product, because on the compact log support exp and its inverse have bounded Lipschitz constants. A cell in either coordinate then meets a bounded number of cells in the other; passing to the joint grid changes each of the entropies by only O(1), by splitting each mass a bounded number of ways.

## The two tails coexist at every scale

For each ε>0, both events J_h<ε and J_h>1−ε have probabilities bounded below by positive constants depending on ε,r, uniformly as h→0. The first uses genuinely blank windows; the second uses independently chosen singleton bands. They need not occur in the same realization.

**Blank window.** Write X as the sum of the independent corrected digits from the [activation law](pollock_all_shift_overlap_dimension_and_gap_clock_20261211.md), with active probability q_p and nonnegative digit O_r(p^−4). At split good primes q_p=7 binom(r,2)/p+O_r(p^−2), at transpositions q_p=binom(r,2)/p+O_r(p^−2); the other large primes have zero. Put P=e^(T/4) and let E be the event that no prime in (P^α,P] is active, with 0<α<1 fixed. The [fixed-field Chebotarev theorem](https://arxiv.org/abs/1803.02823), partial summation, and the convergent quadratic error show that Pr(E)→α^A.

The entropy of the full digit vector up to P^α is A log(P^α)+o(T). Indeed each prime contributes q_p log(1/q_p)+O_r(q_p); the O_r(q_p) includes the bounded entropy conditional on being active, since the union size takes only a bounded number of values. Partial summation gives the leading A log(P^α). The digits up to P^α and beyond P are independent of E. The beyond-P tail has mean O_r(sum_(n>P) n^−5)=O_r(P^−4)=O_r(h). Its grid integer has bounded mean and hence bounded entropy (compare to a geometric variable). The grid integer of the sum is determined by the two grid integers and one carry bit. Thus
```
H(Q_h | E) ≤ A α T/4 + o(T).
```
Choose α small enough that the right side is < εT/4. Markov says, under E, at least half the mass has conditional cell surprisal ≤ εT/2. Its unconditional cell mass is at least Pr(E) times its conditional mass, giving the first assertion. This argument holds for moving grids at arbitrary h, without waiting for an almost-sure long gap.

**Singleton bands.** Use the [full packing proof](pollock_overlap_full_packing_dimension_20261211.md) with the scale chosen from h: at transposition primes the single collision log increment f(p)=log((p⁴−r+1)/(p⁴−r)) has size ≍p^−4 and −f'(p)≍p^−5. Select finitely many bands (e^(a_iT),e^(b_iT)], with 0<a_i<b_i<1/5 and 4a_(i+1)>5b_i. Require exactly one single collision in each band and no other activity in those bands. The probabilities tend to positive constants by Chebotarev and independence. Conditional on this event, and on all digits outside the bands, the marked prime choices remain independent, each with largest atom O_r(e^(−a_i T)). If two tuples differ first in band i the f difference is ≫ e^(−5b_iT), overwhelming all later differences and also h. Thus under the marked event any grid cell has mass O(e^(−B T)) for B=sum_i a_i, even after averaging over the outside digits. By taking the bands narrow with geometric ratio just above 5/4 and top just below 1/5, B can exceed 1−ε. Unconditional cells of mass ≥e^(−(1−ε)T) number at most e^((1−ε)T), so together they have conditional probability o(1) under the marked event. This proves the second assertion.

## Entropy consequences and explicit Shannon bounds

For q>1, Pr(J_h<ε)≥c implies at least one cell has mass ≥h^ε, so H_q/T≤q ε/(q−1). For 0<q<1, Pr(J_h>1−ε)≥c implies the q-moment sum is at least c exp((1−ε)(1−q)T), by writing each contribution as μ_h times μ_h^(q−1). Bounded support gives H_q≤T+O(1). Let ε→0 on both sides. These are genuine limits. They refine, rather than follow from, the earlier conclusions of zero Hausdorff and full packing dimension.

For Shannon entropy the blank event and its complement give
```
limsup H(Q_h)/T ≤ 1−α^A(1−Aα/4).
```
Take α=min(1,4/(A+1)), using the endpoint by letting α↑1. In particular the pair law has upper Shannon dimension at most 5/12; for every fixed r the bound is strictly below 1. An explicit positive lower bound is η/[5e(1+η)]. To see this, use just one band with endpoints a=be^(-u), b<1/5; its singleton probability tends to ηu e^(−ηu), since the single/collision activation probabilities at transposition primes agree to first order and their multiple-activity sum vanishes. The maximal-cell estimate gives conditional entropy ≥aT−O(1). Multiply by this event probability, take u=1/(1+η), and let b↑1/5. No equality for q=1 is claimed.

## Three nearby experiments and an exact diagnostic

- [Prime-activation packing](https://github.com/eliottcassidy2000/math/commit/69bbac7460ebbbf37cf2fbd097db48a1be9e5407) uses marked bands for positive-mass sets. Here we retain both the marked and blank events at each scale and pass to opposite Rényi orders. The [growing-activation Shannon argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796988822526959) uses many chances to find a singleton; the fixed-intensity law retains a positive chance of a macroscopic blank relative to the logarithmic scale.
- [The Pollock iterated-log clock](pollock_overlap_tape_exact_iterated_log_gap_clock_20261211.md) waits for arbitrarily long blank intervals almost surely. The fixed-scale blank here has fixed log-log length and positive probability, which is sufficient for the q>1 moment.
- [Noisy Rule 30 phase sketches](weil_rule30_two_rim_dyadic_jitter_optimal_sketch_20261211.md) optimize all convex divergences with a single nested family. In this experiment the same distribution shows the opposite phenomenon across entropy orders: sparse blank-window cells dominate q>1, while the marked light cells dominate q<1.

The replay checks anchored transposition occupancies and lexicographic separation on three illustrative prime bands. The rational log increments are compared exactly by cross multiplication. The illustrated primes are used as numerical arguments of f, not as an assertion about their cubic splitting classes; the proof supplies the asymptotic band choices.

```javascript
function replay() {
  const check = x => { if(!x) throw Error("replay"); };
  let occupancies=0, separated=0;
  for (const p of [5,7,11,13]) for(let r=2;r<=5;r++){
    let n0=0,n1=0;
    for(let z=0;z<p**(r-1);z++){
      let a=z; const flag=new Set([0]);
      for(let j=1;j<r;j++){flag.add(a%p);a=Math.floor(a/p);}
      n0+=Number(flag.size===r);n1+=Number(flag.size===r-1);
    }
    const falling=k=>Array.from({length:k-1},(_,j)=>p-j-1).reduce((a,b)=>a*b,1);
    check(n0===falling(r) && n1===r*(r-1)/2*falling(r-1));
    ++occupancies;
  }
  const bands=[[11,13,17,19],[101,103,107,109,113],[1009,1013,1019,1021,1031]];
  for(let r=2;r<=20;r++){
    const sums=[];
    for(const u of bands[0])for(const v of bands[1])for(const w of bands[2]){
      let num=1n,den=1n;
      for(const p of [u,v,w]){const g=BigInt(p)**4n-BigInt(r);num*=g+1n;den*=g;}
      sums.push([num,den]);
    }
    for(let j=1;j<sums.length;j++){
      const [a,b]=sums[j-1],[c,d]=sums[j];
      check(a*d>c*b);
      ++separated;
    }
  }
  return {occupancies,separated};
}
console.log(replay()); // { occupancies: 16, separated: 1881 }
```

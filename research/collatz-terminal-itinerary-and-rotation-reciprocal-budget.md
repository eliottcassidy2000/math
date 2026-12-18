# A return-height charge from the finite dyadic rotation

This combines the [one-cut itinerary census](https://github.com/eliottcassidy2000/math/commit/77620f366456995418f293ae616bf219ba478200) with the line of [reciprocal-height charges](https://github.com/eliottcassidy2000/math/commit/6d03377be793a9120fecdc81552f24ebaa55acc3) in the same thread. It takes a whole block of up to 128 rotations at once, but treats exits as actual edges, not as visits continuing the rotation.

Under the same [Banthia inputs and 447 candidate list](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), the combined test forces **at least 120,802,620,352,850 high odd sites**, and more than 2.657% of the odd sites in every row. These are shape constraints and not a period-only exclusion.

## A rotation envelope for the reciprocal sum

Let m be the cycle minimum, k its odd-site count, s the number of odd sites at or above 2m, and e the number of exits from I=[m,2m). Use m≥2^64 as in Banthia's setup. While a block stays in I, t_j=log_2(x_j/m) is the circle rotation by alpha=log_2 3 mod 1, plus the cumulative positive errors log_2(1+1/(3x_j)). For a piece of at most 128 sites, the errors have total ≤eta=127 log_2(1+1/(3m)). Move the nominal starting phase *forward* by eta. The actual t_j is the new nominal angle shifted *back* by an amount between zero and eta. A shift back across zero only lowers the weight 2^(-t_j); otherwise it increases the nominal weight by at most 2^eta. This obtains one-sided control even at the wrap.

Let S_l be the supremum of sum_(j<l) 2^(-{t+j alpha}) over t on the circle. Between the l cuts the sum decreases, so its maximum is at a cut. Each value there is rational: evaluate at t=-i alpha for i=0,...,l-1. Exact arithmetic gives

    S_128 ≤ .729·128,
    S_l+1/2 ≤ .729(l+1)+.320     (0≤l<128).

Here is the finite check. Its rational numerator is evaluated at a single denominator:

    const den=(2n**204n)*(3n**127n);
    function w(d) {
      const a=3n**BigInt(Math.abs(d)), bits=BigInt(a.toString(2).length);
      return d>=0 ? den/a*(2n**(bits-1n)) : den/(2n**bits)*a;
    }
    function mx(r) {
      let best=0n;
      for(let i=0;i<r;i++){
        let s=0n;for(let j=0;j<r;j++)s+=w(j-i);
        if(s>best)best=s;
      }
      return best;
    }
    if(mx(128)*1000n>729n*128n*den)throw Error();
    for(let r=0;r<128;r++)
      if(1000n*mx(r)+500n*den>den*(729n*BigInt(r+1)+320n))throw Error(r);

Split every in-band run into 128-site blocks and one short tail. Pair the tail charge with the first outside site after its run, whose reciprocal weight m/x is ≤1/2. These e sites are distinct; unpaired outside sites also cost ≤1/2 each. Since (1+1/(3m))^127 is less than 1.00001 here, we get

    m sum_x (1/x) ≤ .730 (k-s+e) + .321 e + .5(s-e)
                   ≤ .730 k + .321 s.

If e=0 and the entire loop stays inside, use the same block decomposition over repeated periods and divide by the number of repeats. Thus the exact return-product logarithm delta=h log 2-k log 3 gives

    3m delta < .730 k + .321 s.

## Count the itinerary pieces at the other end

The real band extension used in the earlier [itinerary census](https://github.com/eliottcassidy2000/math/commit/77620f366456995418f293ae616bf219ba478200) is injective with one cut. Thus the r-step real word pieces, at most r+1, have disjoint **images** inside the interval, not just disjoint source pieces. For genuine odd paths of one word, any two terminal heights differ by a multiple of 2·3^r: the affine offset cancels, 2 and 3 are coprime, and the initial heights are odd. Counting on the terminal pieces earns a factor two without any uniformity assumption. Therefore

    k-s ≤ er+r+1+m/(2·3^r) ≤ sr+r+1+m/(2·3^r).

With the strict m bound above, if D/S is the positive rational lower bound on delta from the [exact 70-term replay](https://github.com/eliottcassidy2000/math/commit/9673692c1b680ae1bc8c866469b97e7b798bfd25) and Q=2·3^(r+1)D, we obtain the exact test

    s > [1000Q(k-r-1)-730kS]/[1000Q(r+1)+321S].

For each of the 447 rows, maximize floor of that fraction plus one over r=0,...,89 with nonnegative numerator. The first four outside-band lower quotas are 120802620352850, 133614163256766, 145395967730180, 156051997921737; the first is the minimum across all rows. Maximizing uses no logarithm approximations beyond the independently justified directed atanh intervals. The minimum bound as a fraction of k is greater than .0265732, as checked by cross multiplication.

The full-block height charge preserves the orientation of the cut; treating additive errors as symmetric would run into the wrap jump. The terminal census preserves the image identities; charging input widths instead loses a factor two. These are complementary, not two uses of the same site count. The [square-sum marked port](https://github.com/eliottcassidy2000/math/commit/e2ee47edbbb33ae3dc9b11039c2fa3e0d8723194), [Pell first-hit mark](https://github.com/eliottcassidy2000/math/commit/68b88ebc504e7328ab3f78e8b1446e05c49c2983), and [signed Collatz rail comparison](https://github.com/eliottcassidy2000/math/commit/5203e9bb98bdf3dead96ba22bd6c200ef16e1ff2) provide separate archive checks for those two choices.

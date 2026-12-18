# A multiband Collatz gap budget forces 58 million dyadic crossings

This extends the [minimum-band gap inequality](https://github.com/eliottcassidy2000/math/commit/35ea5ed9f011535640032cead5f6d21c355ccb27) and the [447-period shared budget](https://github.com/eliottcassidy2000/math/commit/9673692c1b680ae1bc8c866469b97e7b798bfd25). It counts actual transitions, not just population outside the minimum band.

For a hypothetical positive primitive cycle, let m be its minimum odd site, k the number of odd sites, and E the number of accelerated edges that change dyadic band I_j=[2^j m,2^(j+1)m). Put L=1+log_3(m/2) and c=log_3 2. Then for E>0,

    k ≤ E(1+4L)+2c E(E-1).

Under [Banthia's reported trajectory and period inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), this forces **at least 58,372,490 band-changing edges** in any cycle with a period among the 447 listed. This is a shape condition, not a period-only exclusion.

## Bandwise bounds

Write n_j for the sites in band j and e_j for edges exiting it. With both ends in band j, the two possible valuations are one and two, the branches are increasing with disjoint output ranges, and at most 3e_j+1 adjacent rank gaps fail to continue inside the band. The proof for the minimum band works verbatim with m replaced by 2^j m. The maximum chain length for band j is at most L+cj, so

    n_j ≤ 1+(3e_j+1)(L+cj).

Each occupied band is visited in one primitive cyclic orbit; if more than one is occupied, e_j≥1. There are no skipped bands between 0 and the maximum J: the accelerated Collatz map grows by strictly less than a factor of two at every odd site x>1, so each upward band change advances by just one. Thus the number of occupied bands is B=J+1≤E, and the exit-weight moment satisfies

    sum_j j e_j ≤ J(J+1)/2+(E-B)J
                = EJ-J(J+1)/2.

The first term is the mandatory exit on every rung; the remaining exits can be charged at the top for an upper bound. Summing the n_j inequalities gives k ≤ B+(3E+B)L+c(3EJ-J(J+1)). For 0≤J≤E-1 the last quadratic increases with J, so it is bounded by its value 2E(E-1). Use B≤E to get the claimed law. If E=0, the earlier single-band inequality applies directly and excludes all listed candidates.

## Exact finite check

The previous [rational-log replay](https://github.com/eliottcassidy2000/math/commit/9673692c1b680ae1bc8c866469b97e7b798bfd25) bounds the available number of gap vertices by an integer at most 68 in the first band, using 2·3^j < m < k/[3(h log 2-k log 3)]. This gives L≤69 for all 447 candidates. The scalar c is strictly below 631/1000 by the exact integer check 2^1000<3^631. With k≥4,300,088,629,776,831 the claimed number follows by the integer comparison

    const k=4300088629776831n;
    const A=E=>277000n*E+1262n*E*(E-1n);
    if(!(A(58372489n)<1000n*k && A(58372490n)>=1000n*k)) throw Error();

The difference from just counting outside one band is that a large number of outer sites could in principle be carried on one long excursion. The weighted rank budget rules out that picture: the exit allowance, rather than the population, has to increase across the occupied rungs. This combines the archive's [Collatz table first-crossing distinction](https://github.com/eliottcassidy2000/math/commit/5203e9bb98bdf3dead96ba22bd6c200ef16e1ff2) and [shared residual matching height](https://github.com/eliottcassidy2000/math/commit/93b33c8315e717059cd3909891ca4138b5456ef0) with the rigorous finite length bounds.

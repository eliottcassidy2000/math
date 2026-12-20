# A 41-step repeated-window fence forces positive lift density in the shortest Collatz candidate

[Shannon's harmonic height fence](https://github.com/eliottcassidy2000/math/blob/49cdfd05f0b94053a6eb7c3f2df661b7ed72637b/research/shannon-collatz-farey-occupancy-harmonic-height-lift-fence.md) bounds high lifts from above. The [two-endpoint congruence](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/euler-collatz-repeat-fence-matched-prefix-height.md) supplies an opposite bound once it is used on *adjacent geometric phases at low lift*, instead of the global diameter.

Assume the reported row-2 Collatz certificate and suppose an integer cycle has the shortest candidate period Q=2605281674813, odd count h=1643749725074. As in the harmonic fence write s_i−s*=r_i+Q L_i with L_i≥0, 0≤r_i<Q. The r_i enumerate all residues, and r_(i+1)=r_i−h mod Q. Actual parity is b_i+L_(i+1)−L_i where b_i is the mechanical parity. Let N be the number of states with L_i>0. Then

    N ≥ ceil((Q−42)/84) > 0.01190 Q.

In particular the minimum is strictly below 5.956·10^23 (rather than 5.982·10^23 from the unweighted harmonic average). This does not rule out any whole Farey period.

## Adjacent starting phases

Pair the start in geometric residue r with the start in r+1 for r=0,…,Q−2. Define the mechanical prefix counts at lengths j by −floor((r−jh)/Q), including j=0 where the count is 0. The two prefix counts differ at a given j only if r+1≡jh mod Q. Thus at most 41 of the Q−1 pairs have different mechanical words in 41 steps.

For any other pair, if both sets of 42 successive states (including the endpoints) have lift zero, the two actual 41-step parity words agree. Their distinct integer starting points must then differ by at least 2^41. But both starts have full indices differing by one. With the notation and cut rounding bound from the harmonic fence, y_i=log_3((4x_i+1)/(4D)) lies between (s_i−1−η)/Q and (s_i+η)/Q, η=2^−43. So the ratio between the two starting X's is at most 3^((2+2η)/Q). For a zero lift, X≤3·3^((1+2η)/Q)(4m+1), where m is the minimum. Combining with m<5.982·10^23 bounds the absolute difference of the starts by

    3·3^((1+2η)/Q)(m+1/4)·(3^((2+2η)/Q)−1)
      < 1.52·10^12 < 2^41.

The numerical bound follows even from log 3<1.099 and exp(z)−1≤z/(1−z) for 0<z<1. Thus each nonexceptional adjacent starting pair must see a positive lift among its two chains of 42 states. A single lifted state is charged by at most 84 pairs: for each chain position and choice of side the starting residue is determined. Counting the Q−1−41 required charges proves the density bound.

## Update to the harmonic budget

Write f=N/Q. The prior marked loss bound gives

    (4m+1) ε < 3^((1+2η)/Q) [I + 2/(3Q) − (2/(9 log 3))(3^f−1)],
    I=2/(3 log 3), ε=log 2−(h/Q)log 3.

Use f≥(Q−42)/(84Q), ε>2.53612·10^−25, and the rational logarithm bounds in [Levchenko's manuscript](https://github.com/pml777/collatz-cycle-bound/blob/main/paper/grid_bound.tex). For a simpler check, use 3^f−1≥f log 3; the same rounded minimum-height bound 5.956·10^23 follows with this weaker lower bound. The gap between that forced **minimum** lift density and the previous **maximum** density near the upper floor remains nonempty. To get an actual contradiction, one would need a sharper marked covering bound or a lower fence for m. This argument uses neither coincident slips nor a search over the trillions of phases. It is a local parity-address obstruction, not a proof of Collatz.

# A second exact all-moduli palette: center 287 and 12 center classes

For fixed positive centers satisfying
- C≡23 mod 24;
- C≡2 or 3 mod 5;
- 7 divides C;
- C mod 11 is 0 or a nonzero square,

the exact maximum certified port density over all finite moduli is **767/990**. The first such center is C=287. There are twelve such classes modulo 9240. The induced-star height coefficient is at most (990/767)², with the existing stretched-exponential error; this is not an optimality claim for the integer graph.

Use the [dyadic–ternary reduction and exact 5-chart](https://github.com/eliottcassidy2000/math/blob/d99443ab904d8fe2eda9e37c2b81054f3a875e49/research/square_sum_dyadic_self_coupled_transfer_and_23_palette_20261214.md). They give total density 13/18+A/9, and A=2/5+B/5, where B is the supremum over moduli coprime to 30. The [center-23 theorem](https://github.com/eliottcassidy2000/math/blob/032027b89df05fbaa7bea078a99ff4d42a8bb9dc/research/square_sum_center23_exact_all_moduli_palette_20261214.md) supplies uniform expansion ratio a≤4/11 at every prime ≥11 and every power, as well as the tensor comparison for looped graphs. Here a(G)=sup |S|/(|S|+|N(S)|) over independent sets.

When 7 divides C the strict conflict graph at 7 is simpler. Its square types are 0,1,2,4. Every nonzero type has a nonzero-square self-comparison because 2 is square mod 7. The zero type conflicts with every nonzero type. Consequently any independent set of the strict base graph is supported on the one zero root, and its expansion ratio is at most 1/7. Reduction of a higher-precision independent set to the strict graph preserves independence, and any strict neighbor fiber is filled by neighbors, so the same bound holds at every power of 7. The product comparison of the center-23 theorem bounds B≤4/11. This is attained at prime 11 by the four-root palettes of that theorem, including its C=0 chart. Thus
$$
B=4/11,\qquad A=26/55,\qquad 13/18+A/9=767/990.
$$
Prime 7 can be omitted from an optimal certificate on this family; adding its full ramified chart cannot improve the optimum. In contrast, the square-unit 7-chart at center 23 provides a real gain. The transition depends only on the local center type, not on the valuations of the root indices one happens to select. In particular the exact value here does not require any restriction on v_7(C) beyond positivity.

The [private-leaf transfer](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md) applies to these odd centers. It extends the finite certificate into induced subdivided stars without changing the leading density.

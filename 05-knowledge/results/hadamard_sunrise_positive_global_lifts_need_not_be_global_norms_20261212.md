# A rational Sunrise lift need not give a rational point of the comparison norm

The [global norm density test](https://github.com/eliottcassidy2000/math/blob/5325ad235edd2fee395df4989e88b778d12504ae/05-knowledge/results/ramanujan_sunrise_global_norm_density_inside_fixed_prefixes_20261212.md) concerns a separate norm equation. Even if the T−9 height comes from a **genuine positive rational Sunrise triple, arbitrarily deep in both balanced disks at 2 and 3**, the rational equation U²+3V²=(T−9)/2 need not have a solution.

Use the chosen global triple (1,b,c), b,c positive integers, and read H=(1+b+c)(1+1/b+1/c)−9. At the auxiliary prime 11, take b≡3 and c≡4 mod 121. The comparison value at (3,4) is exactly H=11/3, and the denominators are units there, so v₁₁(H)=1 for all these inputs. The prime 11 is inert in Q(√−3); a rational norm has even valuation at an inert prime. Hence H/2 is not a rational norm.

Independently, by CRT prescribe b,c as close to 1 as desired at 2 and 3, or constrain them in **any** smaller fixed box around a positive balanced ratio seed at those primes. Choose positive integer representatives. Both local normal forms still hold, there is a genuine global positive rational reciprocal lift by construction, and the extra inert prime still bars the rational norm equation.

## Identical depth with opposite global norm verdicts

For any desired depth choose an integer a>1 with a≡1 to sufficiently high precision at 2 and 3, and set b_0=c_0=a². Then H_0=2(a²−1)²/a², so H_0/2 is a rational square. Choose b,c reducing to b_0,c_0 at 2 and 3 to any further desired precision, and to (3,4) mod 121. For these new positive integer ratios the height H is a nonnorm by the inert prime above, despite H and H_0 and their original marked ratios agreeing through any requested finite 2- and 3-adic levels. Thus the examples can lie inside the global Sunrise image on **both** sides of the norm verdict. This is stronger than constructing arbitrary local norm heights without a Sunrise witness.

There is also a small integer parameter example, not a deep-disk example: the [classified λ=9 rail](hadamard_sunrise_pell_common_shifted_square_20261212.md) gives T=179, with positive triple (3,65,442). Indeed use the (a,b)=(5,34) selector, d=169, g=13. Here H/2=85=5·17 is a nonnorm, although it is a norm locally at both 2 and 3. The exact local normal forms use square-root coordinate changes over their local domains. They cannot be imposed as one rational norm equation on all global positive witnesses.

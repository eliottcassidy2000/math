# Synchronized endpoints are ruled by exact odd-part ratios

The [CRT endpoint criterion](https://github.com/eliottcassidy2000/math/blob/666b0eda576d9637ae488bfb8972f3946222ffb3/research/lonely-runner-synchronized-endpoints-beat-shift-capacity.md) can be solved in closed form on dyadic clocks. Let N=2^h and let B be any nonempty set of positive nonanchor speeds, with e_v=v₂(v)<h. Write v=2^e_v u_v with u_v odd, and let A=gcd(v:v∈B). A common exact endpoint means Nv t is an integer congruent to ±1 mod 2^e_v for each speed (no restriction on that integer for odd speeds).

The complete answer is as follows.

* If all speeds in B are odd, the endpoint set is exactly t∈(1/(NA))Z.
* If there are even speeds, their valuations must all be the common minimum e=min_(v∈B)e_v, which in particular forbids mixing an odd speed with an even speed in a common endpoint. Write b_v=v/A, all odd. A common endpoint exists **if and only if** the b_v all give the same class in (Z/2^e)^×/{±1}.
* In the compatible even case, let r=b_v⁻¹ mod 2^e for any one of them. The complete endpoint set is t=z/(NA) with z≡±r mod 2^e. For e=1 the maximal gap is 2/(NA); otherwise choose 1≤r<2^e and the maximal gap is max(|2^e−2r|, 2^e−|2^e−2r|)/(NA).

This reduces searching over all sign choices to one quotient-residue comparison; in particular different valuation tiers cannot pay simultaneous drops. For example, two even valuation-one speeds always synchronize, but adding even a single odd speed makes the exact three-way endpoint synchronization impossible.

## Proof in the common time coordinate

Integrality of Nv t for all v is equivalent, by Bézout, to integrality of z=NA t. The congruences become b_v z≡±1 mod 2^e_v. Whenever e_v>0 this forces the product odd, so it forces b_v odd and z odd. The condition b_v odd requires e_v=v₂(A)=min e_v. Thus if one speed is even, all must be even of that same valuation. The allowable residue set for z is then precisely the intersection of the pairs {±b_v⁻¹} at that modulus, nonempty exactly when the pairs coincide. Sorted consecutive endpoints give the gap formula.

There is a further cap on how much phase freedom can help. If the anchor-safe interval has length at least the maximal gap, the compatible block synchronizes somewhere in it; if the length is smaller, one can translate a test interval of that length into a gap. The statement concerns an arbitrary supplied interval, not the actual location of a given anchor interval. The [marked CRT atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) suggests taking the common time denominator first; it keeps the exact endpoint class rather than summing analytic capacities independently.

## An explicit restriction and a usable family

At e=3, normalized odd factors 1 and 3 cannot synchronize (their classes mod 8 up to sign differ). In contrast 1,7,9 all share a class. For p=2 and N≥32, speeds 8A₀,56A₀,72A₀ with A₀ odd have a common endpoint in every interval of length 6/(8 N A₀), since b_v≡±1 mod 8 and the endpoint numerators are ±1. If these three speeds sit among exceptions with nominal capacity at most N+23, then each drops eight at that common time and some shift is lonely. Any adequately anchored interval supplies the other hypothesis. This is an explicit finite family criterion, not a proof of the general conjecture.

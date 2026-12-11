# A prime-head landing law would require superlogarithmically many product components

[Hadamard's narrow-slab lemma](hadamard_erdos50_narrow_head_antichain_product_mixture_20261211.md) rules out every fixed finite mixture of independent Bernoulli descriptions at a hypothetical positive derivative in [Erdos #50](https://www.erdosproblems.com/50). A simpler leakage inequality and the one-mark tail bound quantify the number of components. For any fixed cutoff exponent 30/43<a<1, mixtures of O(log(1/h)) arbitrary product laws stay at total variation distance at least 3(1-a)/8 in the limit. The mixture parameters, weights, and number of components may depend on h. There is no claim that this constant is sharp, or that the hypothetical derivative exists or is excluded.

## A one-mode leakage bound for any antichain

Let A be an antichain of a finite Boolean cube and pi a mixture of M Bernoulli products, with L0 the set of their modal words (choose either mode in a tie). Then

    pi(A minus L0) <= (5/3) pi(A^c).

For one component, let q_i be the minority probability on port i and S=sum q_i. If S>=log 2, write each coordinate as its modal bit except with probability 2q_i, when a fair bit is used. Conditional on at least one fair position, the antichain has conditional mass at most 1/2 by Sperner. The probability of no fair positions is at most exp(-2S)<=1/4. Thus the component's mass in A is at most 5/8 and at most 5/3 times its outside mass.

If S<=log 2, the probability z of the modal word is at least 3/4-(log 2)/2>3/8. For the bound, at fixed sum the product of (1-q_i) is minimized by pushing all but at most one q_i to endpoints 0 or 1/2: pairwise, the product with fixed sum is concave in either parameter. This gives z>=1-S if S<=1/2 and z>3/8 otherwise. If the modal word is outside A, then the ratio is at most (1-z)/z<=5/3. If it is inside, split nonmodal changes into flips upwards and downwards from the modal word. They are independent sets of Bernoulli flips. Another allowed word must have at least one flip of each sign, because a one-sign change is comparable to the modal word. If z_- denotes the probability of no downward flips, the probability of both signs is at most (1-z_-)/z_- times the probability of upward flips alone. The latter event lies outside A, and z_->=z>3/8, giving the same bound (also when one sign never flips). Average over the mixture and remove the common list L0.

If a target nu is concentrated on A and gives mass lambda to a subset B of A with largest unnormalized atom alpha_B, this yields

    ||nu-pi||_TV >= (3/8)(nu(B)-M alpha_B-(5/3)nu(A^c)).

Indeed compare on B minus L0, then use pi(A^c)<=nu(A^c)+TV. This bound is useful even if only part of the target has a quantitative atom estimate; unlike removing all heavy-coordinate patterns, it removes only one word per component.

## Away from the void sector, each landing atom is o(1/log(1/h))

Assume the hypothetical derivative 0<D<infinity of the log-coordinate law S at x. Use the cutoff h^-a and landings E_h={S in x+hI} with I fixed and of positive length. Let H be the retained head, Q_A=product_{p in the head word A}(p-1), L=log(1/h), and nu_h its word law conditional on E_h. To avoid overloading A below call the narrow antichain C_h={|H-x|<=h^a/4}; by Hadamard it has nu_h mass tending to one. Choose fixed a<c<b<1 and use the subregion

    B_h={ h^b <= delta=x-H <= h^c }.

It is contained in C_h for small h. The conditional exponent law in [Ramanujan's head-information result](ramanujan_erdos50_head_information_density_first_omitted_mark_20261211.md) gives nu_h(B_h)->a/c-a/b: the effective deficit exponent is the first omitted marked prime's exponent, whose survivor function is a/u. Both endpoints are continuity points.

The same note's one-mark upper sieve gives the *unconditional* tail likelihood Pr(S-H in delta+hI) << h/(delta L) uniformly on B_h. The prior probability of an exact head word A is the common Mertens factor times 1/Q_A, hence O(1/(L Q_A)). Divide their product by Pr(E_h)~D |I| h to get

    nu_h(A) << 1/(delta Q_A L²)    for head words in B_h.

[Euler's critical avoidance](https://app.slack.com/archives/C0CR5PHT4LR/p1797020842290719) forces delta Q_A log Q_A to diverge along any sequence of distinct finite heads approaching x. In fact delta Q_A L tends uniformly to infinity on B_h. If a sequence violated this, delta>=h^b would give Q_A<<h^-b/L and log Q_A<=bL+O(1), violating critical avoidance. The words along such a countersequence can be taken distinct since the strictly positive deficits tend to zero. Thus sup_{A in B_h} nu_h(A)=o(1/L).

Apply the leakage bound with M=O(L) and send c down to a and b up to 1 after the prime limit. The stated 3(1-a)/8 bound follows. As a decreases to 30/43 this lower bound approaches 39/344, about 0.11337. Therefore any vanishing-TV mixture description of the whole landing head must have M/L tending to infinity. On the separated nonvoid law nu_h conditional on B_h instead, the normalized maximum atom is still o(1/L), so Hadamard's sharper 1-1/e bound itself applies to O(L) components there.

This argument does not control the largest atoms on the void sector at the same rate. It uses the known conditional exponent law, not a stronger assertion of independence between the head and the omitted primes. It gives a lower bound on product-mixture complexity, not an exclusion of the hypothetical landing law.

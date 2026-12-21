# One tournament output bit, exact costs on three communication layouts

Use the [six-vertex strong gate](https://github.com/eliottcassidy2000/math/blob/deeed8cb69eab7a8b165a855a79a6faa9117fe68/research/euler-chan-pak-three-party-intersection-gate.md). On m coordinates the one-bit answer is f(x,y,z)=Σ_i x_i y_i z_i mod 2. Local inputs are independent in the sense that all triples are possible. Strings are prefix-free at each relevant message stage, and timing or message termination does not carry free information. Costs are worst-case total bits, not the sum of separate worst-case bounds unless explicitly proved.

## Three exact layouts

**Public one-pass, Charlie alone computes:** exactly ceil(log₂(3^m)). Alice distinguishes all x: if two share a message, set y to all ones and distinguish with a unit-vector z. Given x, Bob distinguishes 2^|x| values of w=x AND y by the same unit-vector test. With total cap C, Alice's length at x must be at most C−|x|, since some Bob word has at least |x| bits. Kraft gives 2^C≥Σ_x 2^|x|=3^m. Conversely use a prefix code with lengths C−|x|, and then Bob sends y on the marked support.

**Public one-pass, the transcript must give the answer:** exactly 1+ceil(m log₂3), for m≥1. After Alice's x, Bob's prefix tree needs one final continuation for w=0 and two for each nonzero w (Charlie can obtain either output). An available depth d forces every Bob word for a nonzero w to have length at most d−1, and the word for zero to have length at most d. Kraft is equivalent to 2^d≥2·2^|x|−1; conversely the same Kraft test constructs Bob's code with a bit left for Charlie where needed. For the outer tree, let d_x=ceil(log₂(2·2^|x|−1)). Note the rounding: if |x|≥2 then d_x=|x|+1, if |x|=1 then d_x=2, and if x=0 then d_x=0. Consequently the exact outer bound is

    C = ceil(log₂(2·3^m−1)).

Indeed the outer Kraft test involves Σ_x 2^d_x, not the unrounded leaf demands. For m≥1 this equals 1+ceil(m log₂3), since 3^m is odd and not a power of two. The unrounded formula is only a lower bound for the fixed three-stage ordering; at m=1 and m=2 it gives 2 and 4 rather than the exact 3 and 5. (If the referee must know the output, output location is part of the protocol.)

**Private chain A→B→C:** exactly 2m. On y=all ones, Alice's message and Bob's message must each be injective as functions of x, since Charlie sees only Bob's message and his own z. Each injective prefix code has average length at least m on uniform x, hence the same x attains a sum of at least 2m. Send x then w in raw m-bit registers for equality. The independent referee model instead costs 3m by the separate injectivity lower bound. Thus at m=5 the same bit costs 8 on the public board with local output, 9 with public output, 10 in a private chain, and 15 in the independent referee model.

## Weighted and longer public paths

Charge α>0 for Alice's bit and β>0 for Bob's bit, with private Charlie output. The exact criterion is C≥βm and Σ_s binom(m,s)2^(−floor((C−βs)/α))≤1. This follows by using those floors as the maximal first code lengths. Therefore the optimum lies in [αm log₂(1+2^(β/α)), αm log₂(1+2^(β/α))+α): use first lengths ceil(log₂ Z−βs/α), Z=(1+2^(β/α))^m.

For r ordered senders before the private last-output party, let s be the surviving support size. The exact recurrence is D₀(s)=0 and
    D_r(s)=ceil(log₂ Σ_{t=0}^s binom(s,t) 2^D_{r−1}(t)).
Conditioned on the public history, the next party's restrictions to the s sites need distinct prefixes (all later inputs except the last can be set to ones). The recurrence follows by Kraft and induction. It implies the uniform bound
    s log₂(r+1) ≤ D_r(s) < s log₂(r+1)+r−1   (r≥2),
by the binomial theorem at each stage, paying less than one bit per ceiling after r=1. In particular D₃(s)=2s+1 for s≥1 and D₄(s)=ceil(log₂(2·5^s−1)). Here D₃ follows because 2^D₂(t) lies between 3^t and 2·3^t, strictly above the former at every t≥1. D₄ then follows by summing exactly, keeping the t=0 term.

## More precise randomized lower bound under interaction

When the output is public, fix z=all ones and then fix all randomness to a tape with average success at least 1−ε on uniform x,y. The ±1 inner-product matrix has operator norm 2^(m/2). Thus a leaf rectangle of size A has absolute signed mass at most 2^(m/2)√A before normalization. The sum of rectangle sizes is 2^(2m); Cauchy–Schwarz over at most 2^c leaves gives advantage ≤2^((c−m)/2). Therefore c≥m+2 log₂(1−2ε). The stronger estimate keeps each transcript bin's size rather than charging every bin as if it contained all inputs. A private output can be made public with at most one further bit.

This is a blackboard analogue of resource accounting, not the [proposed Tate argument's relative-rank model](https://raw.githubusercontent.com/openai/math/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex#L620-L645). It supplies neither the geometric transport lemma nor a reduction from a missing Chan–Pak count.

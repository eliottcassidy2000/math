# The mod-3 wheel reduces the five-symbol fiber base from three to two

Start at an odd integer congruent to 1 modulo 3, use positive half-gaps in {1,2,3,4,5}, and require every endpoint to avoid 0 modulo 3. For a fixed full left register and a pinned span, the maximal fiber has exponential growth base **2**, not the unrestricted base three.

The Pascal parity of the register determines the parity of each half-gap. At any allowed residue, an odd half-gap has exactly two legal choices: 3 holds the current residue and exactly one of 1,5 switches it. An even half-gap has exactly one legal choice, a switch. The first half-gap is known from the register. If there is an even half-gap among the remaining t positions, there are at most 2^(t−1) words even before pinning. If all t positions are odd, the pinned span determines the final residue, and exactly half of the hold/switch words reach either final residue for t≥1. Thus 2^(t−1) is always an upper bound.

For a lower bound take register (2,1,...,1), with t trailing entries. The initial half-gap 2 takes residue 1 to residue 2. [The exact five-symbol language](./riemann-gilbreath-five-symbol-exit-fiber-ternary-growth.md) permits initial 1s as half-gaps until the first half-gap 3, followed by any odd gaps. Under the wheel, if the first trailing gap is 3, all later t−1 slots are independent holds or switches. If the first trailing gap is 1, the state switches to residue 1, so the second must be 3: the other legal choice is 5, which cannot precede the first 3. The remaining t−2 choices are again independent. For t≥3 both branches split evenly across the two possible final residues.

The switching half-gaps alternate 1,5, starting with 1, while every hold contributes 3. Therefore the two possible total spans are **2+3t and 3t**, and each span has exactly **3·2^(t−3)** words in this register. This proves the exponential base with a constant-factor gap of only 4/3 between the global upper bound and the explicit pinned fiber. The global sharp constant is proved below. The imposed wheel is only a residue condition, not primality or consecutive-survivor adjacency.


## Sharp global optimum

The exhibited **3·2^(t−3)** is in fact the global maximum for t≥3.

If any trailing site is even, there is at least one deterministic switch there. A pinned span specifies the parity of the total number of switches and hence the parity of the odd-site switches. If there is at least one odd site, that halves their freely branching choices, giving at most 2^(t−2) words. If every trailing site is even there is at most one word.

If the whole word is odd, write it as 1+2u and translate the alphabet of u to {1,2,3}. Noninitial register entries just scale, so the three-symbol bound is binom(t,floor(t/2)). Its ratio to 2^t is nonincreasing by Pascal averaging and is 3/8 at t=3; hence it is no larger than the exhibited value.

It remains that the first gap is even and all trailing gaps are odd. If the two legal first trailing gaps give different first exits, a fixed register chooses one, and the pinned final residue halves the subsequent possibilities: at most 2^(t−2). Otherwise those choices are symmetric about the even anchor. By reflecting all gap labels x→6−x and negating the initial residue, it suffices to take anchor 2 and legal first trailing choices 1 or 3. With first trailing gap 3, both legal second choices give second exit 1. With first trailing gap 1, the next choices are 3 and 5; they give second exit 1 and 3, respectively. Thus no fixed register permits more than three two-gap starts. For each start, pinning the end leaves at most 2^(t−3) possible continuations. The constructed register realizes all three starts and all these continuations, proving the bound.

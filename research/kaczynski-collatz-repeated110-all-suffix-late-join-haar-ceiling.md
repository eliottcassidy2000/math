# Repeated-110 Collatz: all-suffix late-join aperture and effective finite approximation

2026-12-22. Extends [the odd-ascent ghost-prefix ceiling](https://app.slack.com/archives/C0CR5PHT4LR/p1797954690860479), [the all-length late-side-entry aperture](https://github.com/eliottcassidy2000/each-problem/blob/ebeca75b14d773f8b593c302f3af42aaf6f70862/collatz/late-side-entry-unbounded-budget-ternary-coverage-ceiling.md) and [the fixed-depth repeated-block frontier](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/research/collatz-repeated-growth-ternary-saturation-and-finite-fresh-join-frontier.md). No proof of Collatz is claimed. This prices a specified late fresh-join mechanism while retaining the actual initial height mark.

Use shortcut T(x)=x/2 if even and (3x+1)/2 if odd. Let n=8^k m−5, m positive odd, n>=32. The first k repetitions of 110 take n along the marked −5,−7,−10 ghost cycle, staying above its initial value. A fresh rival at a positive-time landing is any smaller positive integer reaching it with opposite incoming parity. Distinguish the growth packet from the cooling afterwards.

## The new result

For any B>=30, all possible fresh smaller rivals departing at ANY growth block b>=B (with arbitrarily many inverse E and O steps, no bound on receipt length) are contained in ternary cylinder banks of combined Haar measure at most
    2940 D_B^(log_2 3),   D_b = 20(2b+3)^(1/5) / [3(9/8)^b].
This holds uniformly in k even when the positive trajectory contains arbitrarily many blocks. For B=100 the bound is <0.006. It applies to Haar measure of the congruence cover, not to natural density of actual integers for a countable union. The new positive consequence is an effective finite approximation of the entire **eventual** repeated-packet join aperture to any chosen ternary precision/error, independently of packet length.

## 1. Saturation on the true marked ghost

At phase i=1,2 of block b (0-index), let h0=3b+i and s=2b+i. The landing is
    y=xi_i + (3^s/2^h0)(n+5),
    xi_1=−7, xi_2=−10.
It arrived by O. A fresh reverse receipt must start with E, giving z0=2y=−C0+A(n+5), C0=14 or 20 and A=2·3^s/2^h0>=3(9/8)^b. At phase zero after at least one full block the incoming edge was E; a fresh O inverse is impossible because y=9^b 8^(k−b)m−5=1 mod3. Thus only the two marked internal phases matter.

Consider any reverse prefix after this fresh E, with j odd inversions and e even inversions, j<=s. The actual state is
    z=Λ(n+5)−C,  Λ=A·2^(j+e)/3^j.
The shadow −C is an integer legal negative reverse trajectory from −C0: induction on divisibility by 3, as the lifted part is divisible by the remaining 3^(s−j) before each O inversion. The two negative roots −14,−20 are outside the actual negative cycle but flow into it, so no backward shadow path can revisit any state or hit a member of the cycle. In particular the j successive positive odd shadow magnitudes C_i are distinct and none is 1. The positive-magnitude ghost recurrence is C'=(2C+1)/3 on O and 2C on E. Telescoping gives
    2^(j+e)/3^j = (C/C0) ∏_(l=1)^j (1−1/(3 C_l)).
Sort the odd magnitudes, each >=2l+1. Then (1−1/(6l+3))^5 >= l/(l+1) for l>=2 by Bernoulli plus 5(l+1)<=6l+3; for l=1 check (8/9)^5>1/2. Hence the product is at least (j+1)^(−1/5). For every such prefix,
    C/Λ <= C0(j+1)^(1/5)/A <= D_b.
At b>=30, D_b<1 and decreases; thus Λ>=C/D_b>1, and z>=Λ(n+4)>n. NO actual smaller-source receipt can stop until after consuming all s ghost odd inversions. This includes unbounded even delays, and does not just test an eventual multiplier.

At the checkpoint just after the s-th odd inversion (e even inversions so far), the coefficient is exactly
    Λ=2^E, E=s+e+1−h0=e−b+1.
It exceeds one, hence E is a positive integer and 2^E>=1/D_b. Each ghost endpoint satisfies C<=D_b 2^E. For any fixed E there are at most D_b 2^E possible checkpoint paths: the integer ghost endpoint uniquely determines its forward path back to the off-cycle −C0 (no repetitions on this path). The checkpoint state w=z+1 is at least 2^E(n+1).

## 2. Pay every remaining odd digit, and every even delay

Stop at the FIRST smaller actual source. If h additional inverse O's and e1 additional E's occur after the checkpoint, then until that final move w>=n+1. Odd inverses multiply w by 2/3 exactly; even inverses send w→2w−1, multiplying it by at least 2−1/(n+1)>=65/33. Consequently
    (2/3)^h (65/33)^e1 2^E<1.
Since (65/33)^3>(3/2)^5, it follows that E+e1<=3h/5. This budget uses the actual first smaller value, not a slope-only surrogate.

Each suffix with h O's pins at most one ternary residue of n mod 3^h: the checkpoint coefficient 2^E is a unit and each odd inverse consumes one digit. The number of possible suffix words with e1 E's is at most binomial(h+e1,e1). For x=1/3 the factor x^(E+e1−3h/5) is >=1 on the permitted words. Thus their total cylinder mass for one prefix is at most
    x^E · R/[(1−x)(1−R)], R=x^(−3/5)/(3(1−x))=3^(3/5)/2<97/100,
and hence <49·3^(-E). This counts all infinite suffix possibilities by a convergent geometric sum, including those which do not preserve the original 110 structure.

Sum over integer E>=log_2(1/D_b) with the checkpoint multiplicity <=D_b2^E. At one phase this gives
    147 D_b (2/3)^ceil(log_2(1/D_b)) <=147 D_b^(log_2 3).
Both phases cost at most twice this. Finally for b>=30,
    D_(b+1)/D_b = (8/9)(1+2/(2b+3))^(1/5) < 9/10
by concavity. As log_2 3>1, summing the tail over all b>=B gives the claimed bound 2940 D_B^(log_2 3). Exact fifth-power arithmetic verifies D_30<1 and D_100<1/6500:
    20^5(2B+3)8^(5B) C^5 < 3^5 9^(5B)
for (B,C)=(30,1),(100,6500). Also log_2 3>3/2, so 2940 D_100^(log_2 3)<2940/6500^(3/2)<3/500. The same Haar bound applies when n=8^k m−5 is parameterized by odd m, because the coefficient 8^k is a ternary unit. Additional dyadic conditions do not change the local ternary measure.

## 3. A finite constructive approximation regardless of packet length

Define the eventual aperture as the union of ternary residue cylinders on which a fixed finite word gives a fresh smaller rival for all sufficiently large lifts of the prescribed dyadic packet. A word of the form z=P n+Q over a denominator either has a favorable eventual slope (or favorable constant at equal slope) on its congruence class, or does not; exact affine arithmetic decides it. This definition concerns a fixed word and finite dyadic requirement before existential union, not all infinite actual trajectories.

Given error ε>0, choose B>=30 so the late-block bound is <ε/2. At the finitely many early internal landings b<B, y>=n, and stopping the reverse comparison at the actual first smaller z again forces e<=3j/5 if there are j O and e E inverse steps. If j>s, the word is legal on at most one residue class modulo 3^(j−s) of n (its forward landing coefficient has valuation s). The entire J-and-later odd-step tail at an early landing, J>s, is bounded by
    3^s R^J/[(1−x)(1−R)].
Sum over at most 2B positions with s<=2B and choose J so the result is <ε/2. Enumerate only j<J, e<=3j/5, compute the common ternary cylinder union with exact eventual comparison. Its Haar measure differs from the unbounded join aperture by <ε, uniformly in how many repeated blocks are present. This is a quantitative enlargement of the earlier finite-frontier procedure: arbitrary inverse lengths have now been removed with a certified error budget.

The complementary work is genuinely different: joins on the seed itself, early forward positions, the cooling tail after the marked packet, or a new descent certificate that is not an incoming fresh edge. The bound does NOT say the actual integer complement is nonempty, does not classify positive integers on that complement, and does not rule out other orbits.

## Three fresh archive transfers

* [Aliquot-pair twenty-step compiler](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/research/collatz-aliquot-pair-exact-twenty-step-compiler-law.md): the exact ghost-five tranche has a sharply different coverage than unconditioned inputs, and two linked marks need separate descent certificates. Here a finite early bank can be expanded to arbitrary receipt budget with a tail bound.
* [Fibonacci square-sum/Collatz join congruence](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/research/hardy-square-sum-collatz-joins-fibonacci-square-congruence.md): each compatible marked inverse word consumes actual ternary precision; count words only after recording the same landing, before asking for a square or height witness.
* [October Carmichael–Collatz affine commutator clock](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/05-knowledge/results/carmichael_collatz_carry_20261019/clock/COMMUTATOR_CLOCK_MIXING.md): a spectral residue average is not a fixed-composition integer trajectory. Our prefix multiplicity uses the actual off-cycle ghost and first-hit inequality; Haar is used only for the arithmetic cylinders that remain.

The conjecture remains open. This result advances the repeated-110 program by charging all possible late suffixes and offering a finite, rigorously approximable early-frontier target rather than a longer fixed-horizon census.

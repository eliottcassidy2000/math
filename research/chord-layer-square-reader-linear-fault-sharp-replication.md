# The optimal number of copies in a faulty square-read bank

Extend the [sublinear-fault theorem](./chord-layer-square-read-bank-fault-tolerance-no-leading-cost.md). Fix odd p, let m=p^e, L=log m, U=L/log L. On 0≤j≤(m−3)/2 a physical report is j² modulo one chosen positive integer, and bank cost is the sum of moduli, **with multiplicity**. Reports are separately corruptible even if their moduli agree. Let b=2t+s where t erroneous and s flagged erased reports are allowed. If b/U→α≥0, the optimal cost is

    ( min_{k≥1} (2k+α)^2/(2k) + o(1) ) L²/log L.

The lower bound permits arbitrary composite moduli and mixed multiplicities. The upper bound merely takes k copies of every prime through (2+α/k+o(1))L. Copies first improve the leading constant at α>2√2; the k→k+1 transition is α=2√(k(k+1)). For example at α=4 the constant is 16, achieved with two copies, versus 18 with no repeated moduli.

## Necessary surviving lcm

A bank works exactly if the Hamming distance between reports of any two inputs with different gcd labels is >b. Equivalently every deletion of at most b reports leaves a clean label reader. The [balanced-factor collision](./chord-layer-deep-square-read-bank-sharp-landau-constant.md) is uniform over all survivors: if their lcm M is ≤m^(2−δ) and the total cost is polylogarithmic, it constructs a literal pair in the window with agreeing square reads but unequal labels. Thus after every deletion, log M≥(2−o(1))L, uniformly. The known upper construction lets us assume total cost S≤C LU for fixed C. If α=0 the clean lower bound already suffices, so suppose α>0.

## Reduce composites to single prime groups

Fix 0<ε<1/3. Delete all reports with modulus >L^(1+ε); there are at most S/L^(1+ε)=o(U), so the remaining deletion budget b'=b−o(U) is positive. The contributions to the surviving lcm from primes ≤L^(1−ε) are at most π(L^(1−ε))·(1+ε)log L=o(L), even if those primes appear to maximal possible powers. Each remaining modulus contains at most one prime >L^(1−ε), to exponent one, because L^(2−2ε)>L^(1+ε). Group the surviving reports by this named prime q and let r_q≥1 be its multiplicity; reports with no such prime can be ignored in the lower bound. Any further deletion of b' reports must therefore leave at least h=floor((2−δ)U/(1+ε)) distinct prime groups, for any fixed δ>0 and all sufficiently large L, since each surviving group contributes at most (1+ε)log L. Also S≥Σ_q q r_q.

## The exact deletion dual and its price

Write d for the number of prime groups. The least cost in reports to erase d−h+1 of them is the sum of their d−h+1 smallest multiplicities. That sum exceeds b'. For any list of positive integers r_q the sum of its a smallest entries is exactly the maximum over integers k≥0 of

    Σ_q min(k,r_q) − k(d−a).

Indeed, between the a-th and (a+1)-st ordered multiplicities this piecewise linear expression equals the sum; beyond the ends its slopes give the required bound, including a=d. Hence some k≥1 has Σ min(k,r_q)>b'+k(h−1).

The witnessing k is bounded, independently of L for small fixed ε and δ: primes q≤L contribute at most kπ(L)=(1+o(1))kU, and primes q>L contribute at most S/L≤CU. Take ε,δ with h/U>1, and compare. For any of these bounded k, acquiring T copies under cap k costs at least the cost of filling the cheapest prime slots first (exchange any dear slot for an unused cheaper one). To acquire T≥(α+k(2−δ)/(1+ε)−o(1))U, the prime number theorem and partial summation give a cost at least

    [ (α+k(2−δ)/(1+ε))²/(2k) − o(1) ] LU.

The bound on k can be made uniform as ε,δ→0. Passing to that limit proves the lower bound. This proof uses neither independent corruption nor random residues.

## Achievability and phase changes

For fixed k take k separately read copies of every prime through Y=(2+α/k+o(1))L, with positive slack so that θ(Y)−floor(b/k) log Y>2L. This is possible by the prime number theorem; the slack can absorb b−αU as well. Deleting b reports removes at most floor(b/k) prime groups. The remaining lcm exceeds m², so it identifies the exact integer square in the window. The bank costs kΣ_{q≤Y}q, giving the formula. Adjacent costs differ by 2−α²/(2k(k+1)), proving the transition rule and the tie cases.

As in the clean theorem this is for fixed p, and tests a reader for an actual integer offset, not a proof of Collatz or Chan–Pak. Physical independence of the fault sites must not be silently replaced by an adversary that can corrupt all repeated readings of a prime in one move.

# Width 84: reflection inside linked lanes, and one square at 13121

In the [exact square clock](https://github.com/eliottcassidy2000/math/blob/b8301fc0b1ea37c3fb5c36b5f25172a3adc6230e/research/collatz-84-square-shadow-exact-period-and-linked-bank-compression.md), the [reflection fold](https://github.com/eliottcassidy2000/math/blob/e3aa73b1296f3c846ab30f554b7278a3041a10da/research/ramanujan-collatz-84-square-shadow-linked-reflection-quotient.md) is not uniform on the shared exponent lanes. At the last veto prime 13121 the unmarked fold is 6561→3281, but it gives **no** reduction inside the initial live lane: that lane has 2187 square values, all distinct. The exact ternary constraint then cuts this to **one local square evaluation per tape**, not 2187, and no relaxation of shared exponents is needed.

## Census before the full ternary read

Use the eight parity-compatible choices of integrality and dyadic marks, modulo 14755320498 and 131072, from the [shared-state bank](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md). Optionally append e mod 7, giving 56 named lanes. Count raw slots and folded values per lane with physical labels, or use the union of the eight lanes with one common per-prime evaluation table. The counts below are before any row-dependent Legendre veto or exact ternary read.

    bank          8 raw / folded       56 raw / folded       union raw / folded
    p≤1000        122112 / 79324        792960 / 519484       18055 / 11071
    1000<p≤30000  72975336 / 46784388   441613368 / 287312580 10960226 / 6561160

Here is a short exact specification of the census. Enumerate L and the center c per prime as in the reflection replay. Put g=lcm(gcd(L,14755320498),gcd(L,131072)) and project the eight compatible residue pairs into Z/g. For one lane r, fold its L/g slots only if 2r≡c mod g. Then its fixed count is the number of solutions to 2j=(c−2r)/g in Z/(L/g), and the number of values is half of slots plus fixed count. For 56 lanes append the congruence modulo gcd(L,7), and use the new lcm as g. For the union variant, let R be the distinct projected residues of the eight lanes; a doubleton is counted once exactly when both its endpoints are marked. Subtract half the slots in lanes r∈R with c−r∈R, omitting the fixed slots of each self-mapped lane. When no center exists all counts are raw. This uses only short modular arithmetic following the published center scan and was applied to every prime in the bank.

For p=13121, L=6561=3^8, c=1021≡1 mod 3, v₃(14755320498)=1, and all four integrality exponent marks are 1 mod 3. Thus R={1} modulo 3 and its reflection lands in R′={0}; indeed no two outputs inside the live lane coincide. In contrast at p=17 the initial live lane has three slots and the reflection cuts it to two.

## The full ternary read resolves the surviving lane

For any e,f≡1 (mod 3) with e≠f, the same Pell sequence satisfies the exact integer valuation law

    v₃(y_e²−y_f²)=v₃(e−f)+1.

To prove it assume e>f and put t=(e−f)/3. Since U³=485+198√6, write −U³=1+9W, with W≡−√6 mod 3 in the quadratic integer ring. Binomial powering gives ((1+9W)^t−1)/3^(2+v₃(t)) congruent to (t/3^v₃(t))W mod 3, by induction on v₃(t). The √6 coefficient of S U^f W is a unit mod 3 because the real coefficient of S U^f is nonzero mod 3. The √6 coefficient of S U^f is also a unit when f≡1 mod 3 (check f=1,4 using U³≡−1 mod 3). Hence (−1)^t y_e−y_f has valuation 2+v₃(t), while (−1)^t y_e+y_f is a unit. Multiply the two factors.

The width-84 ledger has h≥54 and landing 4 has g=3 in the notation of its linked test. Thus the test imposes y_e² modulo 3^(h−23), of precision at least 31. On the surviving class e≡1 mod 3 this pins e modulo 3^(h−24), at least 3^30, whenever the lane is nonempty. Therefore the local slot modulo 3^8 at 13121 is unique. The apparent two ballot labels at r=1,4 do not introduce two 3-primary slots; they differ in their parity label. The maximum 3-primary part of any square clock in the bank is at most 3^9 already from the ambient bound p+1≤30001. Accordingly, for every other prime the full 3-primary address can likewise be read once, and only the prime-to-3 slots need still be scanned as dictated by the compatible marks. The 2-adic and integrality marks must still be retained for eligibility. This sharpens the verifier, not the proved width.

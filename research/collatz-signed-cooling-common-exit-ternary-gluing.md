# Signed Collatz: the ternary condition for a common odd cooling exit

This is a follow-up to the [dyadic spill synchronization clock](https://github.com/eliottcassidy2000/math/blob/693264db2d2d5459716a05329b468ad740d3a95a/research/collatz-signed-110-spill-synchronization-clock.md), and keeps the marked first-drop distinction of the earlier [late-join work](https://github.com/eliottcassidy2000/math/blob/f62c9092735d6d1943cbe561aba5ff2c501b159b/research/collatz-late-joins-double-exit-and-table-seam.md). It is independent of the assigned Principia work.

Write the plus and minus starts as x = 8^k m - 5 and y = 8^l n + 5, with k,l >= 1. Their shortcut parity prefixes (110)^k and (110)^l end at 9^k m - 5 and 9^l n + 5 respectively. Prescribe exact cooling lengths a,b >= 1, meaning a,b even shortcut steps followed by odd inputs. They can end those runs at the very same odd z if and only if

    b - a = 3 * 9^(min(k,l)-1) mod (6 * 9^(min(k,l)-1)).

When possible, the positive z occupy exactly one odd residue class modulo 2 * 9^max(k,l), apart from the requirement that the resulting m,n are positive.

Indeed solve 2^a z = -5 mod 9^k and 2^b z = 5 mod 9^l. At 9^min(k,l), equate the residues and cancel the units, obtaining 2^(b-a) = -1. The order of 2 modulo 3^j is 2*3^(j-1): 2^2-1 has valuation 1, and cubing an integer congruent to 1 mod 3 increases the valuation of its difference from 1 by one, by the factorization of a difference of cubes. The half-order power is -1, since the only square roots of 1 modulo an odd prime power are +/-1. Once compatible, the larger modulus fixes the residue, and parity fixes its lift. Finally take m=(2^a z+5)/9^k and n=(2^b z-5)/9^l, taking z large if necessary. Exactness is automatic because z is odd.

The split between the tests is useful: the dyadic spill clock asks which seed offsets can cool together; this ternary condition asks if unequal ascents can *end at the same integer*. More particularly, equal cooling lengths cannot give a common odd exit. Nor can asymmetry be paid for by a length gap smaller than 3*9^(min(k,l)-1). (Neither restriction excludes a different kind of meeting.)

## Both first drops can occur at the common odd exit

For each fixed depth k and sufficiently large seed, the first-drop cooling length on either rail is H(k)=floor(k log_2(9/8))+1, provided enough even steps are present. The difference after dividing the spill by 2^j, relative to the start and multiplied by 2^j, is (9^k-2^(3k+j))m+5s(2^j-1), for rail sign s; at fixed k and finitely many j the coefficient decides for large enough m. The odd steps and each completed 110 block climb above the start on both rails.

Fix any k, put a=H(k), and choose b>a in the congruence class above with min(k,l)=k. The function H(l) is nondecreasing, unbounded, and increases by at most one per step, so H(l)=b for some l>k. Choose z sufficiently large in its progression: both rails first drop at z, even though their ascent and cooling lengths differ. Thus both ascent lengths can grow without bound. They also share an even terminal segment, so this does not assert a fresh first meeting at z.

An exact example has k=1, l=18, a=1, b=4, m=56285488236374671, n=27:
- plus starts at 450283905890997363, spills at 506569394127372034;
- minus starts at 486388759756013573, spills at 4052555153018976272;
- both first fall below their own starts at the odd z=253284697063686017. The preceding value 2z exceeds both starts. Their shared even cooling suffix starts no later than 2z.

This proves a gluing law for one explicit family of words, not general descent or a collision property of the single-sign Collatz map.

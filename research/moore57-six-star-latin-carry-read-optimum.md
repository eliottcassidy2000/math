# Four adaptive or five fixed carry reads locate the Latin-star corner

Fix the named 6×12 [Latin-star witness](https://github.com/eliottcassidy2000/math/blob/445777b9163d88c465bd75535a339d23f86255bb/research/weil-moore57-six-star-first-physical-parity-alias-at-twelve.md). Fix the two-by-two assignment split in each group, but allow the two star names to be swapped independently in each group. Subtract all outside contributions. The three group phases yield eight legal local states. Exactly four adaptive high-bit reads or five fixed high-bit reads distinguish them.

For a triple anchor, exactly one star is occupied in each group. A star anchor using two different groups returns high bit equal to the AND of any two specified group literals; both literal signs are available at that same triple anchor. Star anchors inside a group or opposite pair anchors contribute only constants. Thus the query model is exactly the twelve signed pair ANDs on three bits x,y,z.

The first informative query has two ones and six zeros, so three adaptive queries cannot suffice. Ask whether (x,y)=(0,0), then if needed whether (x,y)=(0,1). If either is yes, x and y are known and one query with x as a known gate reads z. Otherwise x=1 and two further gated queries read y,z. This gives four.

For fixed queries, each informative row has two ones on the eight states. Four queries would give eight total ones, whereas eight distinct four-bit codes need at least 0+4+2·3=10 ones. Five suffice: test (x,y)=(0,0),(0,1),(1,0), then (x,z)=(0,0),(1,0). The first three identify x,y; exactly one of the last two is gated by the true x and reveals z.

This is the analogue of the [seven-read double-cycle decoder](https://github.com/eliottcassidy2000/math/blob/70e81f1427d449d70940630fd717949d929fde24/research/moore57-double-cycle-five-carry-bits.md), for known Latin anchors and known assignment splits. It does not reconstruct unknown splits or complete a Moore graph.

## Three exact integer counts, for either Latin table

All nonconstant queries are sums of two specified literals, not just their carry. The full and punctured tables generate the same set of functions: a single named triple suffices for every group pair and both signs of either literal, while pair anchors contribute only constants. Thus their fixed and adaptive sharp budgets agree, regardless of the number of duplicate observations.

Three fixed integer reads suffice: use x+y, x+z, y+z. Their pairwise additions and subtractions recover twice each bit. Two adaptive reads cannot suffice: on the first query choose answer 1, leaving four possibilities; a second count has at most three outputs. So **three ordinary counts, four adaptive carry bits, and five fixed carry bits** are the sharp budgets for both tables. The parity-only read needs exactly two bits up to common complement and can never restore that complement.

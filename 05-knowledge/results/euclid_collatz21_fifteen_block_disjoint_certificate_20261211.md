# Fifteen disjoint increments at depth 21 in the finite inverse Collatz game

December 11, 2026. This is an exact result for the 21-visible **finite inverse Bellman game**, not a result on convergence of positive-integer Collatz orbits.

| Horizon pair | Lower increment | Count | Upper increment | Count |
|---|---:|---:|---:|---:|
| 2556 → 2702 | 295 | 769371746 | 296 | 5469232 |
| 512 → 2702 | 4425 | 641829559 | 4426 | 133011419 |

Both comparisons cover all 774,840,978 entries. For the lag-146 result, the continuation scanner and a separate streaming comparison of the two frozen frames give identical counts. Another independent stream compares the h512 and h2702 frames, with signed lane offsets restored, common raw-max history verified, and both compressed frames fully consumed.

The Bellman operator is monotone and commutes with adding a constant vector. Hence the lag-146 and lag-2190 inequalities persist at every later horizon. Since 2190=15·146 and 4425=15·295, each lane gains 296 at most once across fifteen consecutive lag-146 increments starting at any h≥512. The new rate bracket is

    295/146 ≤ rate ≤ 4426/2190,    width 1/2190.

The [fourteen-block width](euclid_collatz21_fourteen_block_disjoint_certificate_20261211.md) was 1/2044. The raw upper intercept is 10674/2190, attained at h=6 where the raw maximum is 17. Indeed the upper recurrence applies to raw maxima at horizons h≥512, and the fixed prefix includes every base horizon through 2701. No exact rate is inferred.

## Reproducibility contract

The packed format is seven little-endian 32-bit words, 258280326 groups of four bytes (only the first three are physical lanes), then signed little-endian raw maxima for h=0 through the terminal horizon, then 16·367 diagnostic bytes. SHA-256 and headers:

- h512: a2df154b6b503a71e558b1906f85235b8ce227f111e111041b80fb288e8fd47d; (922624,20,512,1017,1036,1039,367).
- h2556: 13d451dced59299304721f18c94a044d7159782ee3482f2958ac83ccd550b112; (922624,20,2556,5147,5166,5169,367).
- h2702: be277790b63161cea1bf2c0eb0b51c36abd5cec96f6f93e1985a933a1f85a20c; (922624,20,2702,5442,5461,5464,367); compressed byte count 263760734.

Add 5442−5147=295 or 5442−1017=4425 respectively to the byte differences. Compare the overlapping raw-max prefixes and maximize 2190·R_h−4426·h over the longer frame. The successor horizon is 2848.

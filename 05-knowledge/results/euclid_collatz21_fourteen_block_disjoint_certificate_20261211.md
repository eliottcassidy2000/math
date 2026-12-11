# Fourteen disjoint increments at depth 21 in the finite inverse Collatz game

December 11, 2026. This is an exact result for the 21-visible **finite inverse Bellman game**, not a result on convergence of positive-integer Collatz orbits.

| Horizon pair | Lower increment | Count | Upper increment | Count |
|---|---:|---:|---:|---:|
|2410 → 2556|295|768807997|296|6032981|
|512 → 2556|4130|647298791|4131|127542187|

Each comparison covers all 774,840,978 entries. The first is the continuation scanner's lag-146 check; a separate comparison streamed the frozen exact 512 reference and the new 2556 snapshot, restored lane offsets, verified the common raw-max history, and consumed both complete compressed frames.

The Bellman operator is monotone and commutes with translation by constant vectors. Therefore the established lag-146 and lag-2044 inequalities propagate at every later horizon. Since 2044=14·146 and 4130=14·295, each lane gains 296 at most once in every fourteen consecutive lag-146 blocks above the checked base. The rate bracket is

    295/146 <= rate <= 4131/2044,
    width = 1/2044.

The earlier [thirteen-block width was 1/1898](https://github.com/eliottcassidy2000/math/blob/3880c44f5c4ff51e6ae9db6ac13c15e95e7735dc/05-knowledge/results/euclid_collatz21_thirteen_block_disjoint_certificate_20261211.md). No exact rate is inferred. The raw upper intercept is 9962/2044, attained at horizon 6 where the raw maximum is 17. For propagation, the checked raw prefix covers the starting residues 512 through 2555 of the 2044-step recurrence.

## Replay contract

Frames use seven little-endian 32-bit header words, then 258280326 groups of four bytes (first three bytes are physical lanes), then signed little-endian raw maxima at horizons 0 through h inclusive, then 16·367 diagnostic bytes.

- h512 SHA-256 a2df154b6b503a71e558b1906f85235b8ce227f111e111041b80fb288e8fd47d; header (922624,20,512,1017,1036,1039,367).
- h2410 SHA-256 1595ad3c28c9c0e2a2fdba77f663c5a70ee3b757ff47b050fbe91d4310a4d83d; header (922624,20,2410,4852,4871,4874,367).
- h2556 SHA-256 13d451dced59299304721f18c94a044d7159782ee3482f2958ac83ccd550b112; header (922624,20,2556,5147,5166,5169,367); compressed size 263819062 bytes.

Add the offset 5147−1017=4130 to the h2556 byte-minus-h512 byte comparison, or 5147−4852=295 for h2410. Compare the common raw-max prefix and maximize 2044·R_h−4131·h over the longer frame. The next candidate horizon is 2702.

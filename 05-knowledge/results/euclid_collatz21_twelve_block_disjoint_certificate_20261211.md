# Twelve disjoint increments at depth 21 in the finite inverse Collatz game

December 11, 2026. This is a certificate for the finite inverse Bellman game, **not** positive-integer Collatz convergence.

| Horizon pair | Lower increment | Number | Upper increment | Number |
|---|---:|---:|---:|---:|
| 2118 → 2264 | 295 | 768371260 | 296 | 6469718 |
| 512 → 2264 | 3540 | 667358820 | 3541 | 107482158 |

Each comparison uses all 774,840,978 valid packed lane values with the exact offset restored. The first line is the continuation scanner's comparison; the second is an independent stream comparison of the packed outputs. The latter also checks the entire common raw-maximum prefix, the hashes, and the frame lengths.

For the finite Bellman operator, coordinatewise monotonicity and additive homogeneity propagate the lag-146 [295,296] bound and lag-1752 [3540,3541] bound from horizon 512 to all later horizons. Each lane can therefore see at most one +296 among twelve consecutive lag-146 increments. The asymptotic bracket sharpens the [eleven-block certificate](https://github.com/eliottcassidy2000/math/blob/7b674b9463fe472bbfd29ed8b4f0a760132ad061/05-knowledge/results/euclid_collatz21_eleven_block_disjoint_certificate_20261211.md):
    
    295/146 <= rate <= 3541/1752,
    gap = 1/1752.

No precise rate is inferred. The maximum of 1752 R_h−3541h on the verified raw prefix is 8538 at h=6, where R_6=17; propagation by 1752 extends this upper envelope globally, so its intercept is sharp for this slope. To extend the raw bound starting at h=512, the interval h=512,…,2263 supplies a complete set of starting residues.

## Exact replay

Horizon 512 compressed SHA256: a2df154b6b503a71e558b1906f85235b8ce227f111e111041b80fb288e8fd47d. Horizon 2264 SHA256: cc81eb7e3fed29f1235505433bfa9df57490259234cbdc86264ed0857e3dbb66 (265778935 bytes). Little-endian integer headers:
    
    (922624, 20, 512, 1017, 1036, 1039, 367)
    (922624, 20, 2264, 4557, 4576, 4579, 367)

After the 28-byte header read 258280326 groups of four bytes; compare the first three columns as signed differences with offset 4557−1017=3540. Skip the diagnostic fourth lane. After the vector, read h+1 signed little-endian integers for the raw-max history and 16*367 bytes for checkpoint metadata, then require clean EOF on both streams. Verify the common raw prefix and the height-six equality.

The next finite check is horizon 2410 against 512, aiming for [3835,3836]. This is an unverified target, not a claimed result.

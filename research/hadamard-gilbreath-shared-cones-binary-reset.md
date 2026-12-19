# Longer shared Gilbreath cones cut the measured off-wall color bank to 3,900 bits

This extends the [23,308-bit wall-free certificate](https://github.com/eliottcassidy2000/math/blob/41818d82dd3044fd47682c167a87d1610d134af4/research/hadamard-gilbreath-wall-free-two-level-supports.md) on the same 8,192 consecutive half-gaps above 3. Rather than only sharing the middle source of a two-level diamond, use one physical value for every site at the base of a cone of depth d. Keep every previously certified domain inside it. The following offline input choices all certify every wall depth, with **no post-source wall reads**, and certify that the entire row at depth 64 has entries at most one.

| Cone depth | Source residues and upper bounds | Off-wall extra bits | Last query depth |
|---:|---|---:|---:|
| 2 | mod 4, observed upper bounds | 23,308 | 61 |
| 3 | mod 4, observed upper bounds | 15,377 | 60 |
| 6 | mod 4, observed upper bounds | 11,244 | 55 |
| 10 | mod 4, observed upper bounds | 10,774 | 55 |
| 6 | mod 4, rounded dyadic bounds | 14,775 | 60 |
| 6 | mod 8, rounded dyadic bounds | **3,900** | **45** |

Here a rounded dyadic source bound is the least power of two above or equal to the true source value, truncated at the known maximum 36. The 3,900 count does not include the source caps or their mod-8 residues; those are supplied measurements. Mod-8 source residues are one additional bit per source compared with the mod-4 setup.

## Streaming exact cone check

A cone is built from left to right. Appending a bottom value creates exactly one new descending diagonal, by taking its absolute difference with the previously exposed diagonal at each height. Reject when any new value is absent from that cell's stored domain. A completed prefix can therefore be shared across options at the next bottom site, without ever granting incompatible copies of a shared input. A candidate apex survives iff this local test produces it. If the ordinary one-step pass already returns a singleton, deeper checking is unnecessary: the true value is retained by induction. At off-wall cells query only each as-yet-undetermined residue bit, in increasing precision. Propagated parity is automatic; at wall cells use the whole remaining support. The direct replay verifies that the actual value belongs to the support at every processed cell.

Once an entire measured row is certified binary, its later absolute differences are XOR, so every later wall entry is automatically at most one. Stopping at depth 64 is therefore exact, not an extrapolation. In particular no color outside the first 45 rows is needed in the last input model. This supplies a finite certificate; neither the source caps nor the remaining colors have been derived from general prime arithmetic.

[Exact replay](../04-computation/hadamard_gilbreath_shared_cones_binary_reset.js). The ray structure is literal absolute differences; no sign-contraction shortcut is used.

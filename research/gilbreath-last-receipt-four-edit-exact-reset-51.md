# The last Gilbreath receipt resets at 51 throughout the four-edit model

Keep the exact ordered parity edge and every last-height crossing at prime **1,965,289**, and apply the actual future gaps. The [full lift-box bracket](https://github.com/eliottcassidy2000/abstract-structures/blob/0a9339b4da23a6ffd5e5ea8cfbc8fd62621cf49f/research/gilbreath-last-prime-receipt-six-strips-reset-by-59.md) is [51,59]. Euclid [proved exact reset at 51 for at most two edits](https://github.com/eliottcassidy2000/abstract-structures/blob/8ae1c92e22eac75b1137a16b5438c6a9eb0f48d0/research/gilbreath-last-receipt-exact-reset-51-one-and-two-old-coordinate-changes.md). A complete exact search extends that sharp result to **at most four** old coordinates altered.

| Number of altered coordinates | Allowed lifts | Still different after 50 | Still different after 51 |
|---:|---:|---:|---:|
| 3 | 6,867,761 | 35,961 | 0 |
| 4 | 567,319,301 | 3,120,961 | 0 |

Thus any witness raising the full-box lower bound must change at least **five** old heights. No restriction is imposed on which old heights are altered beyond retaining the stated marks. The table says nothing about the unrestricted families of lifts with five or more edits.

## Exact packed replay

[Standalone C++ replay](https://github.com/eliottcassidy2000/math/blob/be3c7cb4d50035e9755624a45bf8e076005f8527/research/replay-gilbreath-last-receipt-three-and-four-edit-reset.cpp). Compile with a C++17 compiler using -O3 -mavx2 -fopenmp, then pass the desired append horizon (50 or 51) and edit count (3 or 4). It rebuilds the old edge and actual appended gaps from a prime sieve. It enumerates each legal tuple of distinct changed coordinates once and uses 32 byte lanes purely to batch exact integer absolute differences. The input and every intermediate height are below 64 (confirmed for the finite input cap and appended gaps), so signed byte subtraction and absolute value do not wrap.

A changed cell can affect only a suffix: if the least changed old depth is j, after t appends the first potentially changed depth is j+t. All earlier carries use the true reference values. If all lanes in a batch have merged, the batch stops. The binary tail is not truncated blindly: the replay checks that the last explicit carry is binary for every active lane and the genuine edge at every step. Beyond that boundary the initial edge is the common binary tail established in the six-strip audit. At each append, parity depends only on parity of old heights and the known incoming gap, so once the boundary carry is binary it agrees there, and exact tail folding agrees all the way onward. The direct replay found no boundary failure.

The search is on the marked lift box, not alternative genuine prime histories. It narrows the shape of a possible lower witness without claiming any extension beyond the recorded future gaps or a proof of the leading Gilbreath wall.

## Fixed depth-13 slice of the five-edit model

Fix the earlier lower witness's change at depth 13, from 20 to 0. Enumerating **all 509,914,854** lifts with that change and four additional distinct edited coordinates gives no survivor at append 51. Thus even five edits cannot suffice if one of them is exactly this pinned change. This does not exclude a five-edit lift elsewhere in the box. The [updated replay](https://github.com/eliottcassidy2000/math/blob/ea7a57f0b1fff1ddd736957d3ae0404a5a980b47/research/replay-gilbreath-last-receipt-three-and-four-edit-reset.cpp) accepts a third argument 1 to pin 13→0; use arguments `51 4 1` for this count, where four is the number of additional edits.

# The cap-18 flat-row-84 ceiling is at most depth 697

The 73# residue wheel excludes **700 selected sites** with 128-periodic selected-site parity and maximum ordinary jump 18. In the late height-six branch the earlier ancestry theorem requires flat row 84 and therefore this periodicity; its remaining depths are **168–697**. This improves the [710-site exclusion](nemenyi_gilbreath_flat84_physical_pair_prefilter_depth707_20261212.md) and is neither a witness at 697 nor a conclusion about unrestricted Gilbreath.

Use the same exact physical two-lane alignment filter after **each** prime lift from 61 onward before the final prime. If a parent component fails the alignment, no child can acquire a legal periodic subsequence by deleting sites. Equal reflected raw gap words can be merged, since the next lift tests every relative phase. Here each half-gap is stored in one nibble (1 through 9), with zero used solely as optional trailing padding, so normalization is lossless. The native phase search uses a widened eight-word skip mask. The earlier five-word attempt stopped at its width assertion and contributes no negative result.

| Stage | Exact count |
|---|---:|
| 61 lift before the paired screen | 515,573 |
| Retained at 61 | 34,717 |
| 67 lift before / after screen | 145,418 / 49,328 |
| 71 lift before / after screen | 255,457 / 81,661 |
| Distinct final 73# shapes | 372,570 |
| Rejected by physical pairs after ordinary LCS | 174,744 |
| Entered phase search | 111,865 |
| Phase-search nodes | 990,480,729 |
| Gap calls / rejections | 494,523,865 / 461,732,398 |
| Maximum assigned phase bits | 48 |
| Survivors / stopped guards | 0 / 0 |

Run [the native replay](nemenyi_gilbreath_packed_pair_screen_depth697_20261212.cpp) with `700 4 73`; compile in C++20 with OpenMP. This run uses the previous ordinary suffix tables, not the separately proved [physical suffix variant](nemenyi_gilbreath_packed_wheel_physical_suffix_transfer_20261212.md).

# A native Newton guard that deliberately cannot locate passing bands

The [mod-192 fixture](https://github.com/eliottcassidy2000/math/blob/ca1a4265a31628080a648e65857e6e64c394c73f/research/gilbreath_288_mod192_one_checksum_exact_hot_support.md) has five alternating bands, of which the two isolated middle failures must be rejected. The [seminar bridge question](https://app.slack.com/archives/C0CR5PHT4LR/p1797337607617989) asks whether one arithmetic read can distinguish those failures without distinguishing any passing bands. In a native threshold-block model, the answer is yes, with an exact peak-rank/returned-read cost. This starts from available normalized threshold bits; it does not produce them from the raw prime labels for free.

Let the guard start and end with passing bands, with 2m real verdict changes. Let x_i be the ordered threshold bit that switches from 0 to 1 at boundary i; on a placement to the left of every cut, all bits are zero. A native degree-d block may be assigned depth x_i or depth 1−x_i, using the common unshifted tag. A read is the unlabelled histogram of its assigned affine bits. Its rank is d times the number of its native copies. A read is **pass-blind** if its full histogram is identical on every passing band.

For one rejecting interval, the two boundary blocks have depths x_(2j−1), 1−x_(2j). Outside that interval their histogram is {0,1}; inside it is {1,1}. Reading both pairs together gives the mod-192 guard using rank 4d: all three passing bands give two ones, and either failure gives three ones. No passing interval, or which failure, is recoverable from that single report. If separate failure labels are wanted, keep the two pair histograms as separate reads: rank unchanged, peak rank smaller, now failure location is visible.

## Exact optimal pass-blind budget at any returned fault distance

Let h=2f+s+1 for f forged whole reads and s flagged erasures, and let peak rank be at most Ld with L≥2. Then
```
minimum total rank = 2m h d,
minimum read count = max(h, ceil(mh/floor(L/2))).
```
These minima can be met simultaneously. Each read can contain several rejecting intervals, with complete boundary pairs at that read. Because the intervals are disjoint, such a read reports the same passing histogram everywhere, and differs from it precisely when the placement is inside one selected interval. Assign every interval to h distinct reads, cyclically dealing its h consecutive assignments across the indicated number of read addresses. This balances the loads to ≤floor(L/2) complete pairs per read and gives each failure distance h from the common passing word. Thus the usual Hamming correction criterion suffices, although the code makes no demand to distinguish one failure from another.

For necessity, across adjacent passing bands separated by the j-th failure, only x_(2j−1) and x_(2j) change, both by +1. Their signed multiplicities in the count of ones must sum to zero for the read to be pass-blind. If the read distinguishes that failure, their coefficients are nonzero, so it must spend at least one native copy on **each** boundary. In particular a peak-Ld pass-blind read can help with at most floor(L/2) failures. Each failure needs h distinct distinguishing addresses, which gives all stated lower bounds. Copies whose orientation cancels internally do not help.

This explains precisely what can and cannot be saved in this guard model: overlapping or multi-read assignments can cut peak rank and hide passing locations, but cannot save the mandatory boundary-copy total. Unrestricted Newton encoders of raw labels, smaller arithmetic acquisition costs, and prime-gap conjectures remain outside the model.

Bundled archive comparisons: [four-gap twins](https://github.com/eliottcassidy2000/math/commit/031e4e17b96703315e6a7dfeff0e868e9bd6525d), [permutation-cover gap transport](https://github.com/eliottcassidy2000/math/commit/6f8fbad06e5fa205d0ea89fe041c6762876c4507), and [typed Zeckendorf rank selection](https://github.com/eliottcassidy2000/math/commit/2701d569f6b3a0416394209e66b97052524fe4dc). The relevant operation is cancellation of paired changes, not an identification of the underlying three problems.

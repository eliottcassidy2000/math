# The first Rule 30 shield bit has exactly one bad word per parity row

This concerns the first protected output of the [completion-trie shield](https://app.slack.com/archives/C0CR5PHT4LR/p1797004809393589). In a w-step single-cell light cone, suppose the first 2w input bits are known and the last bit is not. Exactly 2^w of the 4^w known words give an ambiguous output, for every w>=1. No truth-table enumeration is needed for this count.

Let B_t(r) be the t-step output of the interval [r−2t,r]. With f(x,y,z)=x XOR (y OR z),

    B_(t+1)(r)=B_t(r−2) XOR (B_t(r−1) OR B_t(r)).

The unknown endpoint at r+1 can travel to the requested output along just the extreme edge of the cone. Its influence survives precisely when the adjacent OR gate is open at each step, namely

    A_w(r): B_t(r)=0 for t=0,...,w−1.

Left permutivity says B_t(r) is its leftmost bit x_(r−2t) XOR a function of strictly later bits. Thus for every assignment on the other parity of the 2w known bits, solve the displayed gates in descending order of their left endpoints. There is exactly one assignment of the w gate bits. Under independent fair inputs Pr(A_w)=2^(−w), and the ungated parity remains independent fair even after conditioning on A_w.

## Two exact overlap laws

For two endpoints at odd separation the gate pivots have opposite parity, so the combined system is triangular with 2w distinct pivots. Thus those events are independent, even if their cones overlap.

There is exact independence at separation two as well. The recurrence, applied at r+2, says that A_w(r) and A_w(r+2) hold if and only if all three of the following hold:

    A_w(r), A_(w−1)(r+1), x_(r+2)=0,

where A_0 imposes no constraint. In the forward direction both B_t(r+2) and B_(t+1)(r+2) vanish, forcing B_t(r+1)=0. In the reverse direction propagate from B_0(r+2)=0 by the same equation. The equivalent system has w+(w−1)+1 distinct ordered pivots, so its probability is again 2^(−2w).

The overlapping tests at even distances can therefore be different without exhibiting nearest-neighbor clumping. For example at w=4 and separation four, exhaustive comparison gives 32 joint assignments in a 12-bit window, not the 16 that independence would give. This calculation concerns single unknown endpoint influence, not the general multi-output retreat rate; extending the strip of coupled gates is the next step toward the latter.


## An exact strip transfer for every separation

Conditional on A_w(r), the vector (B_t(r−1):0<=t<w−1) is independent fair. Its leftmost pivots are in the free parity; each is a fair bit plus a function of later free bits, after substituting the already solved gate pivots. These driver bits are independent of the s bits to the right of r.

Keep the s−1 interior columns between the known zero column r and the desired zero column r+s. Initialize with fair bits there and impose x_(r+s)=0. Evolve by the displayed recurrence with B_t(r)=0, one fresh driver B_t(r−1), and absorb the path if B_(t+1)(r+s) is one. Let S_s(w) be the number of length-(w−1) surviving paths from all 2^(s−1) initial states, counting the two possible driver labels. Then exactly

    Pr(A_w(r) and A_w(r+s)) = S_s(w) / 2^(2w+s−1).

This gives an exact width-independent transfer for any *fixed separation*, independent of the horizon-sized truth table. At s=4 the surviving state edges (interior bits low to high) are

    0 -> 0,1; 1 -> 7,6; 6 -> 6,7; 7 -> 3,2,

with all other states dead. Counting walks gives S_4(1)=8 and S_4(w)=4w for w>=2: states 6 and 1 each support four continuations of length at least two, and the loop at 0 adds four per further tick. Hence the lag-four joint probability is (w/2) 2^(−2w) at every w>=2. This identifies the first correction as a short strip resonance rather than independent adjacent shield failures.

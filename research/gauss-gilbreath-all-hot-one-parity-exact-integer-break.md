# Exact finite maximum of the all-hot one-parity cooling fiber

[Shannon's universal all-hot rate](./gilbreath-one-parity-all-hot-universal-fiber-rate.md) is exact at every length. For either parity of the positive probe and any cap C≥4, including no cap, the maximum fiber at length n is the integer-break product I(n): maximize the product of positive integers summing to n. Explicitly I(1)=1, and for n≥2,
```
n mod 3 = 0 : 3^(n/3),
          1 : 4·3^((n−4)/3),
          2 : 2·3^((n−2)/3).
```
Thus the hidden-bit rate (log₂3)/3 has an exact finite leading factor, not just an O(1) error. The maximum here does not impose a fixed histogram.

Use the rounded prefix increments D and hidden bits of the cited proof. Each D≥4 forces its terminal bit. The only ambiguity comes from runs of t consecutive D=2, which allow a starting bit 1 to drop once, giving t+1 choices before a reset (or at the end). A run starting at 0 has only one choice. Ordinarily charge t+1 sites to a run followed by its reset, and charge t+1 also to a terminal run (which has only t actual sites). This is a total budget n+1, the exact accounting issue.

* Even probes start at bit 0. If there is any reset, the first run-plus-reset has one choice, so delete one unit of its charged length without lowering its bound. Without a reset the whole fiber has size one.
* Odd probes start at bit 1. If the first increment is a reset, its isolated choice costs one unit more than needed. Otherwise the first run of t twos starts at site zero. The h=1 report distinguishes whether the drop occurs at the first site: a first height 2 cools there; a first height 3 does not. Thus this run has at most t residual choices, both when followed by a reset and when terminal. Again remove a unit of charged length. Later runs keep their usual t+1 charges.

All remaining bounds multiply with total charge ≤n, giving I(n). The integer-break formula follows by splitting a part ≥5 into 3 and its remainder, replacing three 2s by two 3s, and never using a part 1 when n>1.

To attain I(n), put one sentinel of height 3 for the even probe or height 2 for the odd probe. It sets the bit to 1 and in the odd case h=1 stops on the sentinel. For every part ℓ of a maximal partition except the last, use a packet of ℓ−1 twos in the rounded increments followed by one unmarked D=4 reset; it allows exactly ℓ choices by the cap-four marker grammar. For the last part ℓ use just ℓ−1 rounded twos and no reset, again giving ℓ choices. Total physical length is 1+Σparts ℓ−1=n. Terminal twos have no missed nominal probe, so they do not distinguish any residual choice. This builds exact fibers using only 2,3,4.

The archive moves are the integer-break staircase budget, the one distinguished root in a tournament chart, and preserving the terminal return rather than charging it like a completed packet. These are synthetic chosen-probe fibers, not conclusions about consecutive prime gaps.
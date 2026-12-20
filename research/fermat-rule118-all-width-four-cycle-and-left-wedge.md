# Rule 118: one all-width four-cycle and an exact 7/12 left wedge

The [64-rule width-16 comparison](elementary-rules-sixteen-cell-moving-collar-cycle-census.md) found just two one-basin period-four collars, Rules 30 and 118. They separate at larger widths. Rule 118 retains the same four temporal phases at every width: after a short initial spatial offset, advancing three columns in the moving left rim advances the phase by one. The result concerns the forward spatial dynamics, not the stationary center.

Let X_j(t) be the bit at physical site −t+j, with all j<0 zero and X_0=1. The Rule 118 update reads (X_(j−2), X_(j−1), X_j). At pair contexts 00,01,10,11, respectively, the bit map on X_j is identity, flip, constant one, flip.

## Explicit wave

Use phase words W_j written in increasing t mod 4. Set W_0=1111, W_1=0101. Starting at j=2 the three words are

    W_2=0101,  W_3=0011,  W_4=1110,

and W_(j+3)(t)=W_j(t+1). These define all j and a spatial period of 12 from j=2 on. To check the recursion, use the displayed gate table for j=0 through 6. At j≥7, both parents and their child are simultaneous rotations of the triple at j−3, so the equality persists. This is a finite local check of an infinite forward wave.

For any marked initial collar, X_1 flips. The reset context 10 makes X_2 agree with X_1 within two steps. Once these stabilize, X_3 flips once per two steps, with either value matching a unique one of the two phases compatible with X_1. Thus the first four coordinates enter the unique four-cycle by step two. For each j≥4 there is exactly one 10 context per four phases in the parents, so X_j joins the corresponding wave after that phase. Induction gives a unique attractor of exact period four in every collar of width at least four. Width one has one fixed point; widths two and three have one two-cycle.

## A quantitative wedge

For j=4,5,6 the reset phases are 1,3,1, respectively. The phases at j+3 are one earlier mod 4. Once column four resets by time six, the waits between consecutive columns repeat 2,2,3. Thus for j≥4 column j is on the wave by
     
    6 + 7 floor((j−4)/3) + 2 ((j−4) mod 3)
     
for every marked initial row. This is an upper bound, not a sharp transient formula. In particular it gives a wedge of width 3t/7−O(1) at time t. At any fixed phase, every complete 12-cell period in that wedge has seven live cells: the three base phase words have weights 2,2,3, and the four spatial repetitions rotate through all four phases. Consequently the limiting density in the stabilized moving wedge is 7/12 (uniform O(1) discrepancy in each subinterval). This applies, in particular, to the single public impulse.

The 12-space/4-time wave passed all 1,004 local comparisons at j=0,…,250, and 70 sampled forward initial collars of widths 11,…,80 satisfied the universal deadline. In contrast, the [Rule 30 left-front study](fermat-wolfram-256-rule30-gilbreath-edge-atlas.md) only shares the width-16 coarse census, not this all-width conclusion. The stationary center j=t lies outside the proved wedge, so this does not answer any of [Wolfram's Rule 30 questions](https://rule30prize.org/).

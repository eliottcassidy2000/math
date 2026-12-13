# Exact retirement of three columns against a wall of ones

A row (x,y,z) is updated to (|x−y|,|y−z|,|z−1|), with all heights initially integers in [0,M]. Let T(M,h) be the worst first time all columns are ≤h, for 1≤h<M. Then
```
T(M,h)=2(M−h)+1    for M≥4.
```
The small cases are T(2,1)=3, T(3,2)=3, T(3,1)=6. In particular the arbitrary-width bound 3(M−1) in [the constant wall case](https://github.com/eliottcassidy2000/math/commit/ee5599fb4ed8ca667bcdaaed09d45970b66bd479) can be cut to 2M−1 at width three for M≥4. This is exact for *every* intermediate threshold, not just the binary one.

## The two-tick comparison

Write C=z(0). The last column descends as C−t until it reaches zero, and thereafter alternates 0,1. Start its 1,0 pairs at t*=C−1 if C≥1, or at 1 if C=0. With (x,y)=(a,b) at the start of such a pair the new pair is
```
(||a−b|−|b−1||, |b−1|).
```
If b=0 the first output is |a−1|. If b≥1, it is |a−1| for a≤b and |a−2b+1| for a≥b. On a,b≤K this gives both outputs ≤max(1,K−1). Thus after t* the cap on both left columns drops at least once per pair.

Before t*, whenever a two-tick pair at t has z_t=c≥2 and z_(t+1)=c−1, its effect on the middle column is f_(c−1)∘f_c. For a nonnegative middle input b this is bounded by max(1,b−1,c−1), and for b≤M it is bounded by max(1,c−1,M−2c+1). For the left column, if y_t+y_(t+1)>0,
```
x_(t+2) ≤ max(x_t−1,y_t,y_(t+1)).
```
Indeed if x_t≤y_t, each folded value is at most the greater center; otherwise the second fold is the absolute value of x_t minus the sum of both centers. In the descending segment the centers cannot both be zero.

## Align the phases

On odd t≥3 up to t*, we claim
```
x_t ≤ M−(t−1)/2,       y_t ≤ M−(t−1)/2−1.
```
The base has x_3≤M−1 since the first wall 1 lowers the full cap within three ticks. More directly, the last height cannot be M after one tick, the middle cannot be M after two (its last-column ancestor saw that 1), and the left cannot be M after three; any output M needs parents 0,M, so its full ancestor path to the wall must be 0/M throughout. For the middle use its two-tick comparison at t=1 with c=C−1≥2, giving y_3≤max(1,C−2,M−2C+3)≤M−2. To propagate, use z_t≤M−t, y_(t+1)≤max(y_t,z_t), and the two comparisons above. The cap is preserved once the target h has been reached. These odd-time estimates alone handle any deadline 2(M−h)+1 that comes before t*.

If C is positive and even, t* is odd. For C=2 start at time 1 with cap M; otherwise use the odd estimate at t*. The pairs after t* give the bound 2(M−h)+1. The case C=0 also starts at 1, and C=1 starts at 0.

If C≥3 is odd, use even-time estimates x_t≤M−t/2, y_t≤M−t/2−1 up to t*. They propagate by the same two inequalities. If C<M they start at t=2: the middle satisfies y_2≤max(1,C−1,M−2C+1)≤M−2; for x_2=M one of x_1,y_1 must be M and the other zero, impossible when 0<C<M.

It remains to start those estimates when C=M≥5 is odd. At time 4 the middle is at most M−3, by y_2≤M−1 and the two-tick formula with c=M−2. Also y_3≤M−2. If y_2=M−1, then y_3=1, and f_1∘f_(M−1) gives x_4≤M−2 for every x_2≤M. If y_2≤M−2 and x_2≤M−1, the left two-tick bound gives x_4≤M−2. In the only remaining case x_2=M and y_2≤M−2, the initial row must be (0,0,M): the other possible source (0,M,M) has y_2=M−1. Now y_2=1 and y_3=M−3, so the left folds take M to 2≤M−2. This starts the even bounds. From even t* the aligned pairs give a deadline ≤2(M−h) whenever that deadline is after t*; otherwise the odd-time estimates already cover the required 2(M−h)+1.

## Matching witness at each target

Let r=M−h and take the initial row (M−e,M,0), where e=(r−1) mod 2. At time 1 it is (e,M,1). For the first r−1 aligned pairs the middle decreases by one per pair and the far-left bit toggles. At time 2r−1 the left is zero and the middle is h+1. The next left height is h+1, so the cap h is not reached before 2r+1. For M=3,h=1, start (0,0,3); the cap 1 is first reached at time 6, and the general wall bound gives the converse. The other two small cases attain the first-drop deadline three by propagation of a rightmost maximum against the wall.

The paired comparison explains why the width-three notches in the Pascal packet cost an entire tick per later height level, not only one per three drops. Applying this to prime gaps still needs a certified local wall.

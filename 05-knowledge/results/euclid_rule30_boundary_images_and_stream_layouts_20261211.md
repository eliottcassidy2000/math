# Rule 30 with fixed walls: image clock and layout separation

An archive transfer from [Session 131's minimized numeral-stream gates](https://github.com/eliottcassidy2000/math/blob/main/00-navigation/S131.md). This concerns one Rule 30 step on arbitrary framed rows, not the statistics of the single-seed center column.

Let F_w^{L,R} update w bits x_1,…,x_w by y_i=x_(i−1) XOR (x_i OR x_(i+1)), with x_0=L and x_(w+1)=R fixed. Every image has one or two preimages. For w≥1 the exact number of images is
```
I_w(R) = 2^(w−1) + (X_w+X_(w−1))/2,
X_n = X_(n−1)+2X_(n−3) for n≥3.
(X_0,X_1,X_2)=(1,1,1) if R=0; (0,0,2) if R=1.
```
The count is independent of L. Exactly 2^w−I_w targets have no predecessor, and the same number have two. In particular I_w/2^w tends to 1/2, with correction O((λ/2)^w), where λ is the positive root of λ³−λ²−2=0.

**Backward pair proof.** Given the output, rule left-permutivity determines x_(i−1) from the current pair (x_i,x_(i+1)), so there are just the two guesses for x_w. Denote the pair states 00,01,10,11 by A,B,C,D. Reading an output bit right to left maps them to (A,C,D,D) for bit 0 and to (C,A,B,B) for bit 1. Start with the unordered pair AC when R=0 or BD when R=1. Before a merge, group the pair states as X={AC,AD}, Y={BC,BD}, Z={CD}, W={AB}. The transitions on bits 0 and 1 are respectively X→(X,Y), Y→(Z,W), Z→(D,B) with the guesses merged, W→(X,X). Track the numbers of words in those classes. Then Y_w=X_(w−1) and W_w=Z_w for w≥1, giving the recurrence. In X or Y precisely one final guess matches either left wall; of W,Z one matches both guesses and the other neither. Given a merge at any prescribed step, exactly half of words end with the correct left bit: either the two possible merge labels give B and D, or the unread last output bit makes that left bit fair. This gives I_w. Since the sizes of domain and target are the same, missing and double fibers balance.

**Existence recognizer.** For two zero walls and right-to-left scanning of output alone, collapse C,D,CD in the subset automaton to Z. In order X,Y,Z,W,B,A the resulting transition rows on 0,1 are (X,Y),(Z,W),(Z,B),(X,X),(Z,A),(A,Z). Start X and reject only Z. All six states reachable; the accept/reject partition refined by one symbol is {X,W},{Y,B},{Z},{A}, and the next refinement is discrete. Thus six states are necessary and sufficient for unbounded framed width.

**Verification depends on serialization.** In a deterministic row-major verifier (all x bits before any y bit, w known), the states after x must distinguish all I_w possible outputs: a correct completion for one x rejects every x with a different image. For R=0, I_w>2^(w−1), so at least w bits of state are required at that seam. By contrast, zipped labels (x_i,y_i) left to right admit a width-independent *minimal five-state* DFA for zero walls, counting the empty word as valid. Store the previous x and its required right neighbor, or no requirement. In states I (initial left wall zero, no check pending), A (previous x zero, require zero), B (previous x zero, require one), C (previous x one, no requirement), and dead D, the transition rows on labels 00,01,10,11 are:
```
        00  01  10  11
I       A   B   D   C
A       A   B   D   D
B       D   D   D   C
C       B   A   C   D
D       D   D   D   D
```
Accept I,A,C (zero right wall). All states reachable, and acceptance plus one-symbol continuations already distinguishes them. These are the same local checks as reading each four-site gate, but row serialization hides the seam and costs linear memory. The finite-width obstruction is not a claim that the infinite full-line CA lacks a predecessor.

Direct enumeration of all input rows checked the zero-wall counts through width 20, and all four wall assignments through width 18. In the zero-wall case the first counts are 2,3,6,12,22,42,82,158; width 20 has 541,142 images and 507,434 double fibers.

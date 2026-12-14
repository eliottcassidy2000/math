# Prime-wheel repair of a physical fold word: scaling fails, translation has an exact test

Starting from the [half-integer and prime-wheel capacity result](https://github.com/eliottcassidy2000/math/commit/48836e79df638fe93f40348911eaf09b0bfcc5ed), test the scale freedom from [Hadamard's sign quotient](https://github.com/eliottcassidy2000/math/commit/0b85288b9316d32c151d4370a00a5d2aabd9c4a0) and the [weighted Euclidean construction](https://github.com/eliottcassidy2000/math/commit/ed9ecdf34676dc39c881dfd3cf1a43c74af98b27), then use the translation freedom to implement a literal raw-gap-to-driver edge in [Euler's order graph](https://github.com/eliottcassidy2000/abstract-structures/commit/a7d91079aada5b155e0d179f6c5b527480eaa621).

## Exact scale obstruction

Let w be a positive central row of length s, and let B(w) be the odd primes for which its partial prime offsets (twice the partial sums of w, including the initial zero) fill all classes. The positive integer dilates t w passing every prime wheel are exactly the multiples of the squarefree integer Π_{q∈B(w)} q. Indeed nonzero multiplication permutes residues, while multiplication by zero compresses all classes to one. The prime 2 is automatic and primes exceeding s+1 cannot obstruct. Physicality is preserved on this scale ray.

The obstruction is that a successful arithmetic repair by scaling destroys dynamical reset. If B(w) is nonempty then a repairing t is at least 3. Every driver of t w is a multiple of t, so each fold permutes the sign classes x~±x mod 2t (on these classes it is identity or addition of t). On the normalized even rail, 0 and 2 are distinct sign classes; on the normalized odd rail, 1 and 3 are distinct as well, for every t≥3. Thus neither rail's first pair can merge, no matter how many times one repeats that word. Scaling by 2 is qualitatively different: it preserves all odd-prime obstructions and can preserve a nontrivial odd-rail reset, exactly by half-integer subdivision. So an actual wheel obstruction for a usable reset must be repaired by changing the row shape or offset, not by homothety.

## Literal shape-preserving repair by translation

Adding an integer t to every raw half-gap leaves all higher difference rows and their drivers unchanged. Only the first driver e changes to e+t. The prime offsets undergo the shear r_j→r_j+2jt. This gives an exact test: impose positivity, and for each relevant odd q discard the t-residues for which {r_j+2jt mod q} fills the field. These are independent allowed-residue sets, joined by CRT.

For a dynamical target y on a normalized entrance I=[l,u] on one step-two rail, compute the components J=[a,b] of the suffix's inverse image of y (use reflected preimages, intersected with the appropriate rail; for an existing marked candidate Hadamard's one-component reverse pass suffices). The first fold maps I to a connected rail interval, so its image must be inside one such J. For a proposed first driver E=e+t, the possible E values are exactly this union, in each case with the parity that makes I's folded output live on J's rail:

- E≤l: E in [u−b,l−a];
- E≥u: E in [u+a,l+b];
- l≤E≤u: E in [u−b,l+b], and a is the smallest nonnegative height on J's rail.

For the third line the image minimum is the output parity and its maximum is max(E−l,u−E). For the other two lines the image is a translated interval. For an unnamed target it is equivalent to propagate endpoints and demand equal output. When the fixed suffix is physical of length s−1 and N>C_(s−1), no external E can work because external folds do not shrink the entrance. The local CRT shear and these interval tests therefore give an exact filter on one physical degree of freedom.

**Width-eight example.** The admissible row w=(84,126,106,98,114,106,126,84) has common drivers (84,42,22,10,6,2,2,0). It resets 85 odd entrances. For 84 even entrances, only t=−3,−1,1 would reset in this translation family (the suffix cap 44 first forces E∈[79,87], and the endpoint scan then tests all nine). The respective failing primes are 5,3,3; no translate of this one shape reaches the global even-wheel cap of 84. The distinct row (81,39,19,11,27,19,39,81) does reach that cap. This makes precise why mod 3 can suffice for the *global* optimum while mod 5 is decisive in a particular shape class. The displayed admissible rows are not claims about actual consecutive primes.

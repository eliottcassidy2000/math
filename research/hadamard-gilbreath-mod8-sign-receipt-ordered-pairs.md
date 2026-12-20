# The mod-eight append receipt sees only odd-before-even pairs

[Euler's modular receipt](https://github.com/eliottcassidy2000/math/blob/20a5fdb6e1305b95777e59c7d8041fbebe4c9bc1/research/euler-gilbreath-append-sign-seam-modular-receipt.md) identifies the next bit at edit quantum two. At edit quantum four, the two-bit receipt has an exact quadratic normal form, and same-parity pairs cancel before any comparison data is stored.

Use the original folded heights x_j and signs s_j; let f_j=1 when the edited comparison takes the other sign, and o_j=x_j mod 2. Put

    L_j = -x_j product_{i>j} s_i (mod 4), in {0,1,2,3}.
    U = (edited final height - original final height)/2 (mod 4).

Assume the two drivers differ coordinatewise by multiples of 4 and have equal sums, with the append value fixed. The low bit and high bit of U are exactly

    low(U)  = XOR_j o_j f_j,
    high(U) = XOR_j floor(L_j/2) f_j
                  XOR XOR_{i<j, o_i=1, o_j=0} f_i f_j.

Proof. Euler's receipt divided by two gives U=sum_j L_j f_j (-1)^(sum_{i>j}f_i) mod 4. Its linear term is sum L_j f_j. Its signed-interaction term is 2 sum_{i<j} o_i f_i f_j mod 4. Passing from the linear term to its high bit produces the ordinary carries sum_{i<j} o_i o_j f_i f_j mod 2, since floor(m/2) mod 2 equals binom(m,2) mod 2 for the number m of low-bit ones. The two kinds of pairs cancel when the later height is odd. This leaves exactly the displayed ordered cross-parity term. A streaming reader needs a running odd-flip parity and the accumulating high bit; every even-height flip adds the former to the latter.

There is an exact simultaneous linear-summary budget for that quadratic term, when one encodes the odd-height flip tape before knowing the even-height flip tape. Over F_2, each even site asks for the prefix parity of flipped odd sites before it. The distinct nonempty prefix indicator vectors are linearly independent by successive differences, and their number is the number of odd runs followed by an even site. A bank storing those parities is sufficient. It is necessary in the unrestricted tape model: one may turn on just one even site to read any requested prefix parity, so a smaller linear bank cannot serve all later tapes. This lower bound is for the formal two-tape model; no claim is made that every flip tape arises from actual prime histories, or that the mod-eight receipt bounds the wall.

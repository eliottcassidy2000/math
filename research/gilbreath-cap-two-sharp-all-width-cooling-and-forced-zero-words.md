# Exact cap-two cooling: d drive ones suffice at width d

The [all-width pulse-mass bound](https://github.com/eliottcassidy2000/abstract-structures/blob/e0c3b85289fe8287095b6c5686a0ab7967e89c7f/concepts/exact-vs-noisy-traces/gilbreath-five-hot-noisy-drive-sharp-reset.md) is quadratic in width at cap two. Here the exact worst-case bound is **d** drive ones for **d** columns initially in {0,1,2}, regardless of the spacing of those ones. More precisely there is a state-dependent exact criterion that specifies the whole drive word compatible with a surviving height two.

Let p be the initial parity vector. For a hot position j (height two), define W_j(p) to be the infinite binary input word that makes the output of the first j−1 **binary** columns identically zero from the next update onward, given initial parities p_1,…,p_(j−1). This word is unique: at each time the running XOR construction of the next output is affine with unit coefficient on the fresh input. It is supported on at most the first j−1 drive positions. To see this, invert each binary column from right to left: temporal differences recover its input from its output and the prescribed initial bit, adding at most one new position to the support. For no predecessors W is all zeros.

**Exact criterion.** After a finite drive word b, some column still has height two if and only if b is a prefix of at least one of the initial W_j(p) belonging to a hot column.

### Reading a surviving height backward

An actual height two after an update comes from exactly one height-two input and one height-zero input. Trace it left across the updating row until reaching its old height-two ancestor i. Height two traveled through old zeros; the old ancestor received zero from its left. In the parity model, all registers between i and the new position j therefore started at zero and received zero. Consequently W_j(p_old)=W_i(p_old), as extra initially-zero binary columns stay zero on a zero-output prefix. Its first bit is the actual current drive bit, and W_j(p_new) is its suffix after that bit. Iterate through the marked ancestors: the whole past drive must be a prefix of the forcing word of the initial hot ancestor. This proves necessity.

### The earliest hot marker of a compatible word survives

For sufficiency, take the **earliest** initial hot column i having the chosen compatible forcing word. As long as the drive matches that word, its incoming parity is zero, so the actual input at i is either zero or two. At its first possible destruction, the incoming value would have to be two. Trace that incoming two back to an initial hot column strictly left of i. The backward rule implies this ancestor's original forcing word has the same elapsed drive prefix and exactly the same remaining suffix: at the destruction step it passes through zero parity in every intervening cell, including i. So it has the *same full forcing word*, contradicting the choice of i. Thus this designated column itself stays at two as long as the prescribed prefix is read.

The criterion implies the exact worst-case number of ones needed from a specified hot state is 1+max_j wt(W_j(p)); it is zero if the state is already binary. In particular d ones always suffice. For sharpness choose parities on the first d−1 positions making W_d start with d−1 ones, and place a two at d. Such parities exist for any desired drive word of length d−1: choose each binary column's initial bit to make its output eventually zero; this removes at least the last occupied input position at each stage. Then d−1 ones do not cool it. With e possible errors in the recorded drive, d+e recorded ones suffice; the exact noisy decision can instead compare the read word with the finite list of prefixes of the W_j.

As a check, an independent longest-path relaxation over all states {0,1,2}^d through d=8 matched 1+max wt(W_j) at every hot state. All statements concern a verified cap-two seam. They do not supply such a seam, its drive, or a prime-gap bound.

## Every even maximum has the same sharp first-layer bound

For any even H≥2, start in [0,H]^d. Exactly the same backward argument applies to a surviving value H: its two inputs have to be H and 0, and H is parity-zero, so the forcing-word suffix bookkeeping is unchanged. Thus d drive ones eliminate every occurrence of **the top value H**, reducing the whole state to [0,H−1]. This is sharp using a single H in the last column and binary predecessors whose forcing word begins with d−1 ones. The full prefix equivalence need not hold for H>2: other positive even heights are now possible inputs to a marked H, and they can destroy it without producing an earlier H. This is a first-layer elimination theorem, not a bound for removing the odd cap that follows.

## Odd maxima: a Pascal packet along a marked ancestry

There is also a subquadratic all-width bound for removing just one **odd** maximum H≥3. Give each column its actual parity and let u=1+z over F₂, with z exponents indexing the fresh drive bits starting from the next time. The forcing word of a marker at position i is the polynomial
```
W_i(p)=Σ_(k=1)^(i−1) p_k u^(k−1).
```
This follows by eliminating the output generating functions of the binary prefixes one column at a time: if Y_k encodes its future values, then uY_k=Y_(k−1)+p_k, and set Y_(i−1)=0.

Trace a final H back to its old ancestor as above. On any one step the ancestor may travel from old position i to new position j≥i with all intervening old input heights zero. The word W_i loses its initial bit b (the actual current drive), leaving the shifted suffix. If j>i, the newly crossed positions i,…,j−1 have value H and parity one, so the new W_j equals that suffix plus the packet
```
Σ_(k=i)^(j−1) u^(k−1).
```
The weight can increase by at most Σ_(k=i)^(j−1) 2^popcount(k−1). Each column boundary is crossed at most once along a marked ancestry. Its starting forcing word has weight at most i₀−1 for starting position i₀. It follows that a surviving H permits at most Σ_(r=0)^(d−2) 2^popcount(r) base-drive ones: replace each of the i₀−1 starting units by the corresponding missing Pascal-tap bound. Thus 1 plus this sum removes an odd top layer; for d=2^m this is 1+3^m−d. Combining this with d per even layer eliminates all values above one without the quadratic startup term. This is not sharp in the small odd-cap cases: exact finite relaxations through width 9 at H=3 also give only d ones to eliminate the top value. Proving the sharp odd-layer law in general is left open.

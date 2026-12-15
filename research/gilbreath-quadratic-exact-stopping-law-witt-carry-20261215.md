# Exact stopping law of a binary quadratic, including the first Witt carry

This sharpens [the quadratic apex worst-case price](https://github.com/eliottcassidy2000/math/blob/7d65084ca294730fbe42973f61490049c4b88bba/research/gilbreath_quadratic_apex_exact_adaptive_xor_price.md) to every deadline, then applies it to a truncation of Witt addition. The input is uniform on a supplied affine space. Reads are noiseless, arbitrary XORs chosen adaptively; all answers must be correct. Write 2r for the polar rank, and call the radical active if the directional derivative of q on that radical is a nonzero linear functional.

## Exact stochastic optimum

* Quiet radical: no input can finish before read r. At most a fraction 2^(−r) can finish at read r. One tree attains that fraction and finishes all other inputs at r+1. Its mean is **r+1−2^(−r)**.
* Active radical: no input can finish before read r+1. There is a tree that always finishes at r+1.
* These statements include rank zero: a quiet quadratic is constant and an active one is nonconstant affine.

Proof. On an affine cell write q=c+Σ x_i y_i+ℓ(z), with z the radical. An independent probe whose restriction to the radical is nonzero leaves the polar rank unchanged on both answer cells: solve for one radical coordinate. If the read annihilates the radical, choose a symplectic basis making the read one x-coordinate up to an affine shift. Each answer cell drops the polar rank by two. The freed y-coordinate is a new radical line; the two answers toggle its linear coefficient. Thus a quiet parent gives one quiet and one active child; an active parent gives two active children because its original radical functional remains nonzero.

A constant leaf of codimension k has an isotropic direction: it projects to dimension at most r in the symplectic quotient. It follows that k≥r, and k≥r+1 if the radical is active because the leaf direction must also lie in its radical kernel there. For a quiet parent, no unchanged-rank first probe can allow an r-read leaf, and after a rank drop only the quiet answer can reach that deadline. Independent linear probes split a uniform cell into equal halves. Induction therefore bounds the early fraction by 2^(−r). To attain it, read all x_i. If the remaining functional on y and z is nonzero, ask that one XOR; otherwise stop. All quiet early leaves output the majority value: on the unique quiet branch after each rank drop the sign of the quadratic's bias does not change, since the discarded active branch is balanced. Consequently a distribution tilted by outcome alone has the same optimal tree. Conditional on the majority output, the maximal early fraction is 2/(2^r+1); conditional on the minority, it is zero.

For the five-bit prime-screen fixture in the linked note, the polar rank is four. The optimum is two reads on 8 of the 32 screened states, three on the other 24, mean 11/4. This is a uniform promise on the screened cube, not a distribution of actual prime windows.

## First Witt carry: the known low digit can change the answer

In W₂(F₂)=Z/4 write the summands as x_i+2y_i with their high digits y_i known. The high digit of the sum is Σy_i+q(x) in F₂, where q(x)=Σ_(i<j)x_i x_j: for H ones, floor(H/2) and binom(H,2) agree modulo two. Its polar form is B(u,v)=(Σu_i)(Σv_i)+u·v.

* Without the low digit, 2r=m for even m (quiet); 2r=m−1 for odd m, with an active radical exactly for m≡3 mod 4. In the odd case the radical is the all-ones vector and q(1,…,1)=binom(m,2) mod 2.
* With the low digit s=Σx_i already marked, analyze the affine chart with direction H={Σx_i=0}. The restriction of B is the ordinary dot product on H. For odd m it is nondegenerate, of rank m−1, and quiet. For even m the rank is m−2, with radical the all-ones line; the derivative on that line is m/2+s modulo two. This follows by translating by any representative of the marked parity.

Thus with four summands an already supplied even low digit gives mean 3/2 and an odd one gives mean 2. Without that digit the mean is 11/4. Charging a read to acquire it changes the comparison: paying for the low bit first costs exactly 11/4 on the four-summand uniform input. More generally for every even m, paying for the low bit first attains the unrestricted optimum: the two phase means are r and r−2^(−(r−1)), where r=m/2, and the first probe costs one. For odd m, buying the low bit first is strictly suboptimal (it saves at most 2^(-r) in the second stage).

The formula above is the literal addition law for a 2-typical two-coordinate Witt chart, not the full source's mixed-characteristic height argument. [M71548](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M71548.lean) belongs to the original weighted elimination chain; this proof does not assert that its selected prime is 2 or that its certificate can be substituted with this chart. The transferable message is narrower: retaining a lower digit changes the radical of the very same next-stage quadratic. A table of unmarked ranks alone cannot price the next read.

## Replay

The companion solves finite adaptive decision trees by enumerating affine cells up to six free coordinates for unrestricted probes (and checks path interval probes through seven), and compares mod-4 sums and quadratic biases for 524,284 assignments over 51 charts.

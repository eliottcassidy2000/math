# What a random extension of an affine section does to a specified Nim plane

**PROVED.** Fix any four distinct dyadic integers $z_i$, let $R=\max_{i\ne j}v_2(z_i-z_j)$, and put $L=R+7$. Take an affine map $z\mapsto Az+B$ with uniform odd $A$ and independent Haar $B$. Even after prescribing any $s\ge1$ low bits of both parameters consistently, for $H\ge s$ one has
$$
 \Pr\left[\bigoplus_{i=1}^4(Az_i+B)=0\pmod{2^H}\right]
        \le (31/32)^{\lfloor(H-s)/L\rfloor}.
$$
Thus a specified quartet survives at every precision on a joint parameter set of Haar measure zero. Its Hausdorff dimension for the dyadic maximum metric is at most $2+\log_2(31/32)/L$. A countable collection of distinct quartets is almost surely missed in its entirety at complete precision.

For the Collatz application fix any losing four distinct output words $w_i$ and take $z_i=Q^{-1}(w_i)$. Their separation parameter $R$ can be read on the output alone because $Q$ is a tree isometry. The theorem applies to every ordinary affine input section by using its inverse parameters. In particular almost every section misses every *fixed finite-word* plane at sufficiently high precision, although its finite boards admit many successful planes whose labels move with the width. This distinction matters for arguments from a small collection of test planes to the full tensor.

**One uniform chance to fail.** Condition on the low $s$ bits; write $A=A_0+2^s a$, $B=B_0+2^s b$. The four upper inputs have form $c_i+a z_i+b$ with fixed $c_i\in\mathbb Z_2$ and independent uniform new digits of $a,b$. Put $M=2^{L-1}$ and $\delta=1/32$. For each pair the difference $c_i-c_j+a(z_i-z_j)$ modulo $M$ is uniform on a coset with grid spacing at most $2^R=M/64$. Hence the probability that this difference has circular distance less than $\delta M$ from zero is at most $2\delta+1/64=5/64$. A union bound gives probability at least $1/2$ that all four cut points $-c_i-a z_i\bmod M$ are pairwise separated by at least $\delta M$.

Given such $a$, inspect the highest of the next $L$ XOR bits as a function of $b\bmod M$. Shifting $b$ by $M$ flips each summand's bit and leaves their XOR fixed. At each of the four cut points exactly one summand flips. The resulting two arcs on which the XOR is one have combined length at least $2\delta M$. The conditional chance to fail is therefore at least $1/32$ in every block of $L$ fresh digits even for earlier prefixes that have already passed every bit. Iterate to obtain the probability bound. At most $(31/32)4^L$ of the $4^L$ refinements of each surviving parameter cylinder can continue. This gives the dimension bound by covering with successively smaller cylinders.

## A family the rational winner preserves at complete precision

With $F(x)=Q((x-2)/9)$ take the four binary words $w_{ab}=2^a+2^b$ at $(a,b)\in\{i,j\}\times\{k,l\}$, with $2\le i<j$, $j+2\le k<l$. The four outputs have zero XOR. Their inverse raw addresses are the ordinary negative integers
$$
            F^{-1}(w_{ab})=2-3\cdot 2^a-2^b .
$$
Their bitwise complements are $(3\cdot2^a-3)+2^b$. The two summands occupy disjoint binary positions by the gap assumption, so every such rectangle has zero raw XOR as well. Complementing four addresses leaves the XOR unchanged. This gives infinitely many simultaneous protected tests in the Haar-null parameter set. The larger rectangle theorem quantifies the effect on independent upper words and specifies which other denominators share it. [Sparse rectangle law](SPARSE-RECTANGLES.md)

## Pairwise valuations cannot determine the affine incidence

**FINITE-EXACT.** On four-bit addresses the two losing quartets $(0,3,5,6)$ and $(0,3,9,10)$ have exactly the same six valuations in the same pair order, namely $(0,0,1,1,0,0)$. The first remains losing under four of the sixteen integer translations and sixteen of the 128 odd affine maps. The second remains losing under eight translations and forty-eight odd affine maps. This is also the first width with two losing quartets sharing a labeled valuation vector but differing in both frequencies, using increasing order of their representatives. Wider arithmetic tests must retain more than the binary tree distances. [Integer replay](affine_plane_escape.py)

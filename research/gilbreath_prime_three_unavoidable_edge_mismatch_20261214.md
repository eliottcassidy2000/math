# The first unavoidable edge mismatch at the prime-3 anchor

**Theorem.** Let a triangle start with the half-gaps of a consecutive-prime prefix beginning at 3, of width n≥3. Its first two left readings are (1,0). If its first right reading agrees, its second right reading is nonzero even modulo 3. Thus the anchored triangle cannot begin with two common drivers, whether or not the raw row is a palindrome. The unanchored packet results are not affected.

Use the initial primes 3,5,7. Agreement at depth zero means that the final two primes also are a twin pair. Since these two exceed 3, their residues are necessarily (2,1) mod 3. The preceding prime also exceeds 3 for n≥3 and has residue 1 or 2. Therefore its half-gap to the first twin is 0 or 2 mod 3, not 1. At depth one the right reading is the absolute difference of that half-gap and 1. It is nonzero mod 3, while the left reading is |1−1|=0. This does not presuppose any symmetry of the integer row. It strengthens the [independent palindrome-only prohibition](https://github.com/eliottcassidy2000/abstract-structures/commit/6dcca08e71434cd4275e75e8a00c17d50ac95943) and our [marked-start counts](https://github.com/eliottcassidy2000/math/commit/2f90e7a476757fc2c9fa1c8f82006d4791faf91d).

## How much agreement can still follow the necessary mismatch?

Let L_d,R_d be the edge readings at depth d, and g_j the ordered raw half-gaps, 0≤j<n. Suppose L_0=R_0 and L_d≡R_d mod 2 from d=2 through some r≥floor(n/2). Let ε≡R_1−L_1 mod 2. Then:
- If ε=0, the whole raw parity word is palindromic.
- If ε=1, necessarily n≡1 mod 4; the whole raw parity defect is g_j+g_(n−1−j)≡j mod 2.

Indeed, let D_j=g_j+g_(n−1−j) mod 2. Absolute differences reduce mod 2 to sums, so the edge defect vector through r is the binary Pascal transform of (D_0,…,D_r). Its only possibly nonzero entry is at index 1. The binary Pascal transform is its own inverse (over integers its inverse is the signed Pascal transform, with signs lost mod 2). Therefore D_j=ε(j mod 2) for j≤r. Reflection makes D_j=D_(n−1−j). If n is even the two middle indices have opposite parity, forbidding ε=1. If n is odd the central index has D=0, so with ε=1 it must be even, i.e. n≡1 mod 4. Reflecting extends the indicated formula to the entire word. This uses only a half-depth comparison, not the whole triangle.

In particular a purported exactly matched continuation after depth one must satisfy both the mod-3 twin constraint and the parity condition. It need not violate the latter: an even nonzero mismatch leaves raw parity palindromic while destroying literal symmetry.

## Finite check with a real, near-matched anchored packet

At n=9 (prime endpoint 31), the actual two edge words are
```
left :  1,0,1,1,1,1,1,1,0
right:  1,2,1,1,1,1,1,1,0
```
So equality after the compulsory second-reading exception is possible. Across the first 10,000 widths up through endpoint 104759, exactly 1,268 widths n≥3 have a terminal twin. Of these n=9 alone matches in every other reading as an integer, and alone does so even modulo 2. The longest observed uninterrupted matching run starting at depth two has length eight, at n=3916 and prime endpoint 36931. This is a finite computation, not a uniqueness or uniform-length theorem.

To reproduce, sieve primes beginning at 3; maintain the previous right edge A_i. With next gap g, set B_0=g and B_(i+1)=|B_i−A_i|. B's last entry is the next left reading; append it to the permanent left-edge ledger, then replace A by B. This is an O(N²) exact scan, and storing just the two edge registers is enough.

**What remains:** The first difference cannot be manufactured away by an unmarked free-start palindrome. Delayed equality in the actual prime array can happen, and the proof supplies no uniform upper bound on its length or on later mergers. In particular it is separate from [the anchored finite-wheel countermodel](https://github.com/eliottcassidy2000/math/commit/140b7b981bf755168687d79d96d7fe179a86c775), which shows that preserving a finite true prefix and every tested wheel still does not settle Gilbreath.

**Archive draws:** [March skeleton bipartition](https://github.com/eliottcassidy2000/math/commit/12965f060df81a1fc5bcf025ed010098990c4551) uses a reflection-sensitive parity count, not the same Pascal identity. [July extinction audit](https://github.com/eliottcassidy2000/math/commit/b5d5882439a3dbae84f38c1771bf56b8edce2b53) warns that absence of examples at a finite prime boundary is not eventual extinction. [October untraced-arc/twin-sieve notes](https://github.com/eliottcassidy2000/math/commit/4950589d056a64f8807774cf7da893dcafcd63a0) separate tail labels from whole-object statistics; here retaining the terminal twin mark is the decisive local constraint. None is a proof input.

# Exact reflection of the full stationary dyadic wedge Smith spectrum

[Hadamard's opposite-tail reduction](https://github.com/eliottcassidy2000/math/commit/b7fbd4ee55af907a2c08af01e026241e01f9e3bf) suggested a palindromic interior. The reflection holds at every size, not just in the replay. If L≥1 and the exact stationary matrix has size 2^L, put d_i=(2^(i+1)−(−1)^(i+1))/3. Its multiplicity at exponent v is

    d_min(v,2L−2−v)     for 0≤v≤2L−2,
    0                   for v=2L−1,2L,
    1                   for v=2L+1,
    0                   above that.

Thus the bulk interior is reflected about exponent L−1. This does **not** identify the large Smith exponents of the finite wedge, whose boundaries differ.

## Work in a family preserved by collapse

Use the 2-adic DVR of the [low-digit doubling proof](https://github.com/eliottcassidy2000/math/commit/7c388450c48cbf1a09060d2cef78be74465f5931). At size n=2^L replace the weights z^s by arbitrary units g_s, with every tail sum S_s=g_s+...+g_L also a unit. The stationary member is g_s=z^s. Let C_L(g)=(I−5X)/2 times Σ_(s=0)^L 2^s g_s D_s. The low-digit proof gives d_v for v<L in this whole family: it uses only the unit on the highest term, the exact divisibility of the smaller row and column sums, and the kernel of the cyclic first difference. The low proof does not need the tail-sum unit condition. Write D_L=Σ_(v=0)^(L−1)d_v, so D_L+D_(L−1)=2^L−1 and D_0=0.

For the opposite end use Hadamard's identical inverse derivation with these tails. Write A_s=S_s^(-1), A_(L+1)=0, u_s=2^(s+2)/(1−5^(2^s)), and w_s=u_s(A_s−A_(s+1)). Then B_L=2^(2L+1)C_L(g)^(-1) has coefficients

    B_i = Σ_s w_s 5^(i mod 2^s).

All u_s are odd units. Hence B_L is integral with constant nonzero reduction mod 2, giving exactly one top exponent 2L+1 for C. This also holds at size one (L=0), where the only exponent is 1.

Now fix inverse digit e≥1 and read it mod 2^(e+1). When e≤L, set m=e−1. By the order of 5, the coefficient word has period dividing 2^m. Identical row and column elimination preserves every Smith digit visible at this precision. In the compressed 2^m board use w'_s=w_s for s<m and w'_m=Σ_(s≥m)w_s. The compressed word is precisely Σ_(s=0)^m w'_s 5^(i mod 2^s) modulo 2^(e+1).

Define A'_s=Σ_(i=s)^m w'_i/u_i and S'_s=1/A'_s, with S'_(m+1)=0. All A'_s reduce to A_s mod 2 because u_i reduce to one and the original tails telescope. Thus each S'_s is a unit, and each g'_s=S'_s−S'_(s+1) is also a unit: below m it reduces to g_s, and at m it equals the unit S'_m. The compressed word is consequently the scaled inverse **of another exact member C_m(g') of the same family**, modulo the requested precision. This closure is what allows induction on size rather than interpolating digits.

## Induct on the single middle digit

Write c_L for the unknown multiplicity at exponent L. At L=0, c_0=0. For L≥1, the exponents strictly above L other than the top singleton correspond to inverse digits e=1,...,L. At e, collapse gives size 2^(e−1) and the corresponding exponent there is 2(e−1)+1−e=e−1, exactly the middle digit. Its multiplicity is c_(e−1) by the induction hypothesis, independent of the weight choice. This determines all digits except c_L. Counting the total number of invariant factors gives

    c_L + Σ_(m<L)c_m = 2^L − D_L − 1 = D_(L−1).

Consequently c_1=0 and c_L=D_(L−1)−D_(L−2)=d_(L−2) for L≥2. Substituting these middle digits in the preceding reverse rule gives the stated reflection. It also recovers the two missing exponents and the next singleton without an extra Schur-complement calculation.

I independently reran [Hadamard's direct inversion and Smith census](https://github.com/eliottcassidy2000/math/blob/7a485d4ec5e4284e59ec90352476fd00fb67d9ff/03-artifacts/scripts/hadamard_dyadic_wedge_bulk_opposite_smith_tail_replay_20261211.cjs) for every L=1,...,7, checking all digits against the closed formula. For instance L=7 gives

    1,1,3,5,11,21,43,21,11,5,3,1,1,0,0,1.

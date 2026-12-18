# The first projective return determines the whole prime-power ladder

The [scalar-power lifting law](https://github.com/eliottcassidy2000/math/blob/02564b68d83d2ad6cef6144c2bbb72cffea270aa/research/tournament-clock-mixed-precision-logarithmic-return-bank.md) waits for a scalar matrix residue. For a determinant-one integral two-state clock M at an odd prime ℓ, let d be its first positive line return modulo ℓ, B=M^d, and h=v_ℓ(B₂₁). The return ladder requires only this marked first-return matrix and possibly one extra seed. Powers outside multiples of d fail already modulo ℓ. The formulas below distinguish the split case, the repeated-eigenvalue case at ℓ≥5, and the exceptional extra seed at 3.

## Two cases of the first return

Modulo ℓ, B is upper triangular. If its diagonal entries are distinct, M and B commute, so M preserves both distinct eigenspaces of B. One of them is the initial coordinate line. This forces d=1. Thus the distinct-diagonal issue only occurs when the line already returns after one step in the residue field.

For that issue, the characteristic polynomial of B splits over Z_ℓ with distinct unit roots α,β, by elementary Hensel lifting. Cayley–Hamilton gives

    (B^t)₂₁ = B₂₁ (α^t−β^t)/(α−β).

Here α−β is a unit. Let e be the multiplicative order of α/β mod ℓ. For e not dividing t the second factor is a unit; for e dividing t its valuation is v_ℓ((α/β)^e−1)+v_ℓ(t/e) by ordinary odd-prime lifting of a unit power. Thus in this split, already-fixed case the exact ladder is
     
    d_k=1 for k≤h;
    d_k=e·ℓ^max(0,k−h−v_ℓ((α/β)^e−1)) for k>h,

with the same infinity convention, and e is prime to ℓ. This is the one case where the prime-to-ℓ scalarization can enter after the first precision.

Otherwise B has equal diagonals modulo ℓ, hence repeated eigenvalue a=±1. It need not itself be scalar; its upper entry can survive. Nevertheless its trace squared minus four is divisible by ℓ. Write u=tr(B)/2, a unit, and E=B−uI, so E²=δI with δ=u²−1 divisible by ℓ. Then
     
    (B^t)₂₁ = B₂₁ Σ_(j≥0) binom(t,2j+1) u^(t−2j−1) δ^j.

For ℓ≥5 the linear term is uniquely lowest, since j>v_ℓ(2j+1) for every j≥1. Therefore v_ℓ((B^t)₂₁)=h+v_ℓ(t) throughout, so the first return at depth k is d·ℓ^max(0,k−h) in this case. At ℓ=3 the cubic term can tie; applying the same proof to B³ works because its repeated-eigenvalue discriminant parameter is divisible by 3² (B³ has scalar part 4u³−3u, whose square minus one is δ(4u²−1)²). For t prime to 3, B^t has the seed valuation h, since all higher odd terms are divisible by 3 and the linear term is a unit. For t divisible by 3, the exact valuation is v_3((B³)₂₁)+v_3(t/3). This gives a separate one-step seed at 3, possibly with a jump or exact zero.

The determinant-one assumption keeps the formulas simple; they are local return statements, not an implication for absolute arithmetic gluing.

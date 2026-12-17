# The twenty-odd double-square ray has unbounded finite first drops on both cooling branches

Retain the [sharp 29-inverse square rival and square chord after twenty odd shortcuts](https://github.com/eliottcassidy2000/math/blob/aff81fbf73143b47ba626270f0c754bcd2fd1359/research/collatz-twenty-odd-second-cooling-sharp-29-double-square.md). There is no single first-drop address on this Pell ray. On **each** of the two- and three-halving branches, the first drop can be postponed arbitrarily long, while both squares and the original fresh meeting remain. More precisely for any H≥1, infinitely many lifts on each branch first drop at
```
1 + floor((21+H) log_2 3).
```
For H=10 this is shortcut 50. The proof uses the marked Pell stride and finite parity words, without expanding a large positive Pell solution. It does not assert an infinite positive ascent.

## The chord root has a full dyadic register

In the source's notation the starting seed is x=2^20 u−1 with u=(4c²+5)/D and D=2^22+3^20. The marked Pell variables obey X=2^15 c, Y=9z and X²−K Y²=N, with K=20945872230 and N=4837154307850. The given marked stride in exponent is 24576=3·2^13. The fundamental unit a+b√K has a≡279035 and b≡261042 modulo 294912, hence a≡3 mod 4 and v₂(b)=1. Every marked Y is odd, by the norm mod 4 and the divisibility of X.

For the unit raised to 2^s, s≥1, the √K coefficient has valuation s+1 and its scalar coordinate minus one has valuation at least s+2. This follows from squaring and the norm-one equation: the new √K coefficient is twice the old one times an odd scalar, while the new scalar minus one is 2K times the square of the old √K coefficient. The first squaring gives the asserted bounds. Odd multiples preserve both bounds by binomial expansion. For two marked exponent indices differing by h, the unit power relating them has s=13+v₂(h). In the formula for ΔX the √K term times K Y has valuation s+2. The scalar term times X has strictly larger valuation. Therefore v₂(Δc)=v₂(h): the chord root on the marked stride visits every residue modulo every power of two, exactly once over the corresponding index period. The same stride keeps the source's ternary mark, so this does not select an independent Pell lift.

## Two short bridges and the first-drop address

The odd terminal value after h cooling halvings is y=(3^20 u−1)/2^h. Use these two virtual 2-adic values, and otherwise keep the positive integer orbit:

| h | virtual y | parity word from y to −1 | v₂ of the virtual chord square |
|---:|---:|:---|---:|
| 2 | −17/3 | 1000 | 2 |
| 3 | −5/3 | 10 | 0 |

Both displayed y are odd, so the cooling counts are exact. The maps are literal at these virtual values: −17/3 goes to −8,−4,−2,−1; −5/3 goes to −2,−1. Substitute u=(2^h y+1)/3^20 in c²=(D u−5)/4. The resulting two chord squares are
```
h=2:  (−65·2^20 −20·3^20)/3^21,
h=3:  (−37·2^20 −13·3^20)/3^21.
```
After removing their respective even valuations 2 and 0, each has odd part 1 mod 8. Thus both have square roots c₀ in the 2-adics. Near such a root of valuation d, restrict c≡c₀ mod 2^(d+2). The map c↦c² fills the cylinder of c₀² modulo 2^(2d+3), by the exact valuation of (c−c₀)(c+c₀). The bridge to −1 has odd numerator and denominator 2^(h+length) on u, while c² ↦ u has an extra factor of 4. Hence after the bridge the register covers all odd residues when h=2 and all dyadic residues when h=3. All preceding parity bits agree with the virtual bridge because the selected c keeps those bits fixed.

It is now possible to prescribe H further odds and then r successive halvings. No prefix up to the bridge can drop for sufficiently large x: there are twenty initial odds and at most six intervening shortcuts, so its multiplier is at least (3/2)^20/64>1. Further odds only increase it. Take r so the total denominator is the first power of two to exceed 3^(21+H). The odd count at this chosen first drop is 21+H, and all inequalities are strict in the affine slope. Therefore the same inequalities hold for every sufficiently large positive lift of the parity word. The fixed dyadic constraint on the exponent permits arbitrarily large exponents, so the finite first-drop witnesses are truly positive and retain both square marks.

## Exact small checks

```js
const assert=x=>{if(!x)throw Error("bridge");};
const K=20945872230n,N=4837154307850n;
assert(K%4n===2n&&N%4n===2n&&279035%4===3&&261042%4===2&&24576===8192*3);
const D=2n**22n+3n**20n;
assert(D===3490978705n);
assert(((-65n*2n**20n-20n*3n**20n)/4n-3n**21n)%8n===0n);
assert((-37n*2n**20n-13n*3n**20n-3n**21n)%8n===0n);
assert(3n**20n>2n**26n);
assert(2n**49n<3n**31n&&3n**31n<2n**50n);
```
This is the twenty-odd analogue of the [fourteen-odd two-branch construction](https://github.com/eliottcassidy2000/math/blob/c3c48717b9634ffb3fa54e4bc4745b7ef3d978af/research/collatz-fourteen-odd-double-square-both-branches-unbounded-finite-first-drop.md), but it uses a different marked stride and different virtual landing for each branch.

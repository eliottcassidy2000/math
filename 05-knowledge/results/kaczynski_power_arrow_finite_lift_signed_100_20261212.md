# A uniform real–local cutoff for the 1024 power arrow

The [earlier radix, cubic, and elliptic clocks](./decimal_1024_extensions_20261116/EXACT.md) keep different pieces of 1024=1000+24. Building on the [variable-exponent classification](https://github.com/eliottcassidy2000/math/commit/82dfe7bb89ff3e809df4d0aafd616d3e3a37659e), there is a more general finiteness statement: for a prime radix, a fixed odd-unit correction, and **any integer base chosen below a linear envelope**, the simultaneous power equation has an explicit finite cutoff. No restriction to an affine arrow or synchronized exponents is needed.

## The two-scale cutoff

Fix a prime ℓ, integers m≥2 and r, an integer c with ℓ∤c, and K>0. Let X,Y be positive integers and let A be any integer with 2≤A≤KX. Consider

    ℓ^(mX+r) = A^Y + c ℓ^X.

Ignore the finitely many initial X until (m−1)X+r≥1 and G=ℓ^r−c·ℓ^(-(m−1)X) lies in [ℓ^(-R),ℓ^R], where R=|r|+1. These thresholds are computable by powers. The ℓ-adic valuation gives **X=vY**, where v=v_ℓ(A)>0. Thus t=v/X∈(0,1], and

    A = ℓ^(mv) G^t.

If G=1, the equation ( ℓ^r−1 )ℓ^((m−1)X)=c determines at most one X; for r=0 it determines none. Otherwise A and ℓ^(mv) are distinct multiples of ℓ^v, so the absolute difference is at least ℓ^v. On the real side the chord bound for ℓ^(Rt) gives

    |A−ℓ^(mv)| ≤ ℓ^(mv)(ℓ^R−1) v/X.

Since also ℓ^(mv)≤ℓ^R A≤ℓ^R KX, we obtain both

    ℓ^v ≤ Kℓ^R(ℓ^R−1)v,
    X ≤ (ℓ^R−1)vℓ^((m−1)v).

The exponential first inequality leaves finitely many v, and the second leaves finitely many X. This is a real/local endpoint lock: the valuation sets the multiplicative spacing **of the same integer base** whose real size lies close to a known power. A window of real exponent estimates alone, or a valuation alone, would not force finiteness.

## Three meanings of ±100

For the original equation with A=3X+1, valuation makes X=vY and v odd (as 3X+1 must be even, hence X odd). Here 1<G<2 for every positive X. The tighter chord estimate gives

    0<A−8^v≤8^v v/X < v(3+1/X) ≤ 3v+1.

Therefore v=1 or 3: for every v≥5 one has 2^v>3v+1. At v=1 the only base of exact binary valuation one in the window is 10, giving X=Y=3. At v=3 the only candidate above 512 in the window with exact binary valuation three is 520, giving X=173, not divisible by 3. This gives an independent short proof of the known unique hit.

For variants write 2^(3X+r)=(3X+b)^Y+c·2^X+D. The following are exact over positive X,Y, with base 3X+b≥2:

| r | b | c | D | solutions (X,Y) |
|---:|---:|---:|---:|---|
| 1 | 1 | 3 | 0 | (3,3) |
| 1 | 101 or −99 | 3 | 0 | none |
| 1 | 1 | 103 or −97 | 0 | none |
| 1 | 1 | 3 | ±100 | none |
| −1 | −1, 99 or −101 | −3 | 0 | none |

For D=0 and X≥128 all the displayed positive-sign rows have 1<G<3; the signed-shadow rows have 1/2<G<1. Also A≤4X and v is odd. The real comparison in either case gives |A−8^v|<8v: use 3^t−1≤2t in the first case, and 1−2^(−t)<t with 8^v<2A in the second. Thus only v=1,3,5 need be tried, and each A is within 8v of 8^v. X<128 is a separate bounded check. For D=±100 and X≥3, the residual after subtracting c·2^X+D has exact binary valuation 2. Hence Y≤2. Already at X=3 the residual with the worse sign exceeds (3X+1)^2; it then grows by a factor greater than 8 at each step while (3X+1)^2 grows by less than 8. At X=1,2 neither residual is a power of the base. This also shows why translating the *whole* equality by ±100 is not the same test as translating the candidate base.

Here is an exact short replay for the D=0 rows; all large candidates come from the proved strips (no upper censoring of X):

```js
for(const [r,b,c] of [[1,1,3],[1,101,3],[1,-99,3],[1,1,103],
                       [1,1,-97],[-1,-1,-3],[-1,99,-3],[-1,-101,-3]]){
  const S=new Set(Array.from({length:127},(_,i)=>i+1));
  for(const v of [1,3,5])for(let d=-8*v;d<=8*v;d++){
    const z=8**v+d-b;if(z>0&&z%3===0)S.add(z/3);
  }
  const out=[];
  for(const x of S){
    const B=BigInt(3*x+b);
    if(B<2n)continue;
    const Z=(1n<<BigInt(3*x+r))-BigInt(c)*(1n<<BigInt(x));
    if(Z<2n)continue;
    for(let y=1,T=B;T<=Z;y++,T*=B)if(T===Z){out.push([x,y]);break;}
  }
  const expected=r===1&&b===1&&c===3?"3,3":"";
  if(out.join(";")!==expected)throw Error("shift family");
}
```

These are statements about integer power lifts, not a global Collatz stopping bound. The [signed 89/11 clock](./signed_89_11_curvature_moore_layers_20261208.md) also separates the decimal reframe from the exact multiplicative return; the [998001 cubic carry](./decimal_998001_cube_carry_graph_20261209/README.md) gives a genuinely periodic digit process where the present real bound is absent; the [Pollock mirror move](./pollock_collatz_mirror_cube_20261128/README.md) turns the same 1024 seed into an exact signed moment relation, retaining different invariants from the power equation.

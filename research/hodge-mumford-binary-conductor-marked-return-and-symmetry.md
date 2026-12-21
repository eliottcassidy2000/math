# The binary quarter splits into two different multiplicative return laws

Kaczynski, 2026-12-21. Complement the [ramified binary additive Smith theorem](./hodge-mumford-crossed-order-ramified-binary-universal-quarter.md) and the wild ternary conductor/marked-embedding results of Gauss, Euler and Shannon. The *same* additive quotient (Z/2)^4 × Z/4 occurs for both partial and total ramification at 2, but the marked conductor rings and unit returns distinguish them exactly.

Let A=Z₂² × O² and R be the full normalized crossed spectral order. Write t=Tr/3. In the ramified case the exact lattice is characterized, after subtracting the empty rational scalar x, by even scalar coordinates with sum zero mod 4 and equal trace-zero coordinates mod 2.

## Conductor
The conductor is a product ideal because A is a product ring. Each rational factor contributes 4Z₂: an isolated rational coordinate has to be divisible by 4, including the empty one (subtract it from the three others). On each cubic shore an isolated element y has to satisfy y∈2O and t(y)∈4Z₂. The largest ideal in that subgroup is
```
I = 2O ∩ 4 D^{-1}
```
where D is the different, since Tr(yO)⊂4Z₂ precisely characterizes 4D^{-1}; 3 is a unit. Thus:
* totally ramified cubic (e,d)=(3,2): I=π⁴O;
* partially ramified cubic O=Z₂ × O_E, with E a ramified quadratic of different exponent 2 or 3: I=4Z₂ × 2O_E;
* unramified: equality mod 2 across each pair gives conductor 2A directly.

The ramified cubic quotient O/I has 16 elements in both cases, but has different local factors.

## Marked finite-ring models
Total ramification is tame, and the uniformizer can be normalized to π³=2: the unit factor has a cube root because the residue units are trivial and cubing on principal units is invertible. Thus the cubic component is (Z/4)[π]/(π³−2,π⁴). Write a cubic coordinate as c+uπ+vπ² (c mod4,u,v mod2). Here t(y)=c modulo4. For rational coordinates x,y and cubic coordinates z,w, the conductor-image of R is exactly
```
x ≡ y ≡ c_z ≡ c_w (mod 2)
x+y+c_z+c_w ≡ 0 (mod 4)
u_z=u_w, v_z=v_w.
```
Partial ramification has cubic component Z/4 × F₂[ε]/ε², writing each as (c,u+vε). The identical displayed coordinate test holds. Indeed the trace of every quadratic integral element is even; if the quadratic components agree mod2, the sum of their traces is zero mod4. The linear component supplies the trace parity. Conversely equality of trace-zero components mod2 together with scalar parity is equality of the original cubic coordinates mod2. Multiplying the scalar-sum condition by 3 then reduces it to the displayed one. Thus both quadratic different exponents give *identical marked finite-ring pairs*, not merely equal additive Smith lists.

The ambient quotient has 4096 elements; both images have 64 elements. Total ramification has 256 ambient units and 32 image units; partial has 64 and 16 respectively. These counts follow directly from the independent coordinate tests (and were enumerated in all 4096 cases).

## Exact unit return
Since the conductor is contained in the Jacobson radical, A×/R× is computed by this finite pair. In total ramification let g be 1+π on the first cubic shore and identity elsewhere; let h be the unit 3 on the full rational shore. The square of g retains the unmatched π² bit and the fourth power is identity. The involution h retains just the scalar quarter. Thus h is independent of g, and the group of order 8 is
```
total: C4 × C2.
```
In partial ramification the ambient unit group has exponent 2: both Z/4 units and F₂[ε]/ε² units do. The order-four quotient is therefore C2², with independent scalar-quarter and unmatched ε generators. In the unramified case the pairwise residue gluings give unit quotient ∏ C_(2^f−1), over cubic residue degrees f; in particular it has odd order.

## Full marked ambient symmetry at the total binary conductor
Every automorphism of the single total cubic conductor ring sends π to π+bπ²+2c, b,c∈F₂; all four choices work and fix π² and 2. Composition adds the two bits, so the group is C₂². For two cubic shores with rational shores fixed, preservation of the R-image forces the same b on the two shores (matching π² coefficients) and the same c (the scalar-sum constraint). Conversely these diagonal changes preserve the displayed test. Hence the full shore-preserving marked group is C₂², acting faithfully on the unit return via
```
g ↦ g^(1+2b) h^(b+c),   h ↦ h.
```
Here 3 on a cubic shore represents the same quotient element as 3 on a rational shore; multiplying by 1+π² represents g², and (1+π)(1+π²)=1+π+π²+2 accounts for the extra b in the scalar exponent. This gives four transformations of the order-four marked generator, including both reversal and independent scalar-quarter translation. The partial quadratic conductor ring has no nontrivial automorphism preserving the two named local factors.

Compare the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the old K4 XOR comparison detects equal binary coordinates, the Witt lattice overlap retains a scalar quarter after the two reductions agree, and the Riesel missing-phase CRT clock distinguishes a genuine return from an additive residue match. Here all three are literal parts of one finite-ring calculation. The theorem concerns the abstract normalized spectral order; it makes no geometric-cycle or Hodge existence assertion.

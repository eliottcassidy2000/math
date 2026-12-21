# The quinary diagonal torus has a Fibonacci critical-rank correction

Use [Gauss's quadratic normal form](gauss-cubical-critical-characteristic-ternary-rank.md) at p=5. For the directed Cartesian product of d directed 5-cycles, quotient by the diagonal translation line. For d≥2, let r=d−1 if 5 does not divide d, and r=d−2 otherwise, and let j=d−1−r. The number of 5-primary cyclic factors of the quotient critical group is exactly
```
5^(d−2) − 1 + 5^j · 2^(r−1) · F_(r+1),
```
with F₁=F₂=1. In dimensions 2 through 6 this gives 1, 8, 36, 184, 752. At d=5 the radical gives five copies of the same three-variable calculation. This is a rank statement, not the full Smith form.

## Factor the nilpotent multiplication

The normal form is a nondegenerate diagonal quadratic in r variables in the characteristic-five group algebra truncated at fifth powers, with j free radical variables. Nonzero diagonal coefficients do not change any single-variable Jordan type. Squaring one truncated variable splits it into a length-three even-power chain and a length-two odd-power chain. Let V_a be a length-a module over A=F₅[t]/t⁵, with the tensor action t(x⊗y)=tx⊗y+x⊗ty.

Discard projective (length-five) blocks temporarily. The kernel of A→V_a is V_(5−a), the syzygy ΩV_a. Tensoring this exact sequence with another module gives a projective middle term: A⊗V_b with diagonal action is free, since changing variables from x,y to t=x+y,y leaves the relations t⁵=0,y^b=0. Comparison with the ordinary projective presentation then shows that replacing one factor by its syzygy applies Ω to the stable tensor product. Also Ω² is the identity on the nonprojective blocks. Thus the nonprojective part of (V₂⊕V₃) raised to the r-th tensor power is 2^(r−1) copies of T⊕ΩT, where T is the nonprojective part of V₂ raised to the r-th tensor power.

## The four-state walk

Tensoring V₂ with V_a for 1≤a≤4 produces V_(a−1)⊕V_(a+1), omitting V₀ and discarding V₅. Indeed in F₅[t,x]/(x²,(t−x)^a) the two relations on 1,x give a presentation with determinant t^(2a) and gcd of entries t^(a−1), since a is a unit mod 5. So the nonprojective multiplicities are a walk on the path with vertices 1,2,3,4, starting at vertex 1 and taking r steps. The total number of walks is F_(r+1): the square of the path adjacency on either parity class is the two-state Fibonacci transfer matrix up to swapping coordinates. Equivalently the totals begin 1,1,2,3 and satisfy the Fibonacci recurrence by the two-step matrix identity A⁴−3A²+I=0 on the full path.

Each complementary pair V_a⊕V_(5−a) has dimension five and kernel dimension two. A projective block of dimension five has kernel dimension one. Therefore total kernel dimension in r truncated variables is 5^(r−1)+2^(r−1)F_(r+1). Multiply by 5^j for the radical variables and subtract the one free rank to obtain the displayed critical-group formula.

This is a literal Fibonacci transfer on four named Jordan sizes, not an approximation of the modular rank. The underlying digraph is the quinary diagonal quotient, not the full Paley tournament.

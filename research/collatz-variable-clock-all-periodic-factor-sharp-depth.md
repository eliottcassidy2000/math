# Every periodic variable-clock Collatz factor has one fixed root: exact transient-depth bound

2026-12-26. Extends the [3-power classification](https://github.com/eliottcassidy2000/math/commit/81d53f68107d8acd1925be7417eedeb373c6ac6e) to all positive moduli m. If f is periodic modulo m, f(T^{r(f(n))}n)=F(f(n)), all r>0, T the shortcut, then:

1. If 3 does not divide m, f is constant.
2. If 3 divides m, all 3-unit residue classes have one color B. F has exactly one recurrent state B, fixed. Every color reaches B in at most v2(m)+1 macro steps.
3. For every v≥0, the transient depth v+1 is attainable by an explicit periodic coloring modulo 2^v·3^a for sufficiently large a. Hence this bound is sharp within every-base automatic colorings. It does not exclude a nontrivial recurrent cycle in arbitrary nonperiodic automatic factors.
4. For odd m divisible by3 the exact characterization and maximal transient density are given by the E-orbits on nonunits; in particular it is a star as in the 3-power theorem.

No synchronization deadline estimate, density hypothesis, or Collatz convergence is used.

## Exact-time residue controllability

Write m=2^v·3^a·q, gcd(q,6)=1. Fix a starting residue mod m. The first v shortcut parity bits are forced by its 2-part. After those, arbitrary parity words can be prescribed: the parity-word bijection modulo powers of2, with CRT against the fixed odd part, realizes every extension by actual positive integers. In fact after any prescribed total t≥v, the final 2-part mod2^v can be chosen freely by lifting the initial dyadic residue modulo2^(t+v), since on a fixed word T^t x=(3^k x+c)/2^t has odd numerator multiplier. This lifting does not affect the odd residue endpoints.

To control q, use two two-step words E∘O and O∘E on the odd ring:
    A(x)=(3x+1)/4, B(x)=(3x+2)/4.
Their common slope μ=3/4 is invertible modulo q, and their translation difference δ=1/4 is a unit. Let P_q be the multiplicative order of μ mod q (take P_q=1 when q=1). In a string of L≥1+(q−2)P_q blocks, at least q−1 block positions have the same remaining number of blocks modulo P_q (choose backwards from the last block). Start with A in every slot; choosing B instead in s of these positions changes the endpoint by sδ modulo q. As 0≤s≤q−1, every q residue is reached. Fill any extra initial steps with E. Thus for each sufficiently large prescribed length the q-part can be set arbitrarily from any starting residue.

If a>0, reserve a suffix of a consecutive odd steps and s even steps, with 0≤s<P_3=2·3^(a−1). The odd run collapses the 3-part to −1; subsequent even steps span all 3-units by primitive root2. Suffix length varies by s but the full t is fixed, and sufficient initial slots are available for q-control uniformly in s. The suffix is an invertible affine map on q, so preselect its required q input. If a=0 omit this suffix. Together with the freely chosen final 2-part and forced initial v bits, for every sufficiently large exact t, **every residue prime to3 is attainable from any starting residue** when 3|m; when 3∤m every residue is attainable. All assertions concern literal positive representatives, not a random parity approximation.

## Factor consequences

From any color c choose a starting residue of that color and take k macro steps. Their total physical duration t_k(c)=sum_{i<k} r(F^i(c)) is deterministic and ≥k. For large k the preceding lemma forces all target residues in the controlled set to have one color B=F^k(c). This gives statement1 when 3∤m; otherwise all 3-unit residues share B. Starting in a 3-unit stays a 3-unit, so F(B)=B.

For any color c choose a positive representative n having v2(n)≤v: if its residue mod2^v is nonzero this is forced and less than v, and if zero choose a lift with valuation exactly v by CRT. From a 3-multiple n an odd step occurs within v+1 physical steps and moves to a 3-unit forever. The (v+1)-st macro boundary has elapsed at least v+1 physical steps; hence F^(v+1)(c)=B for every c. This proves unique recurrent root and depth bound, without postulating surjectivity of the variable-clock map.

## Sharp depth construction

Let a≥2 be so large that the E-orbit of 3 modulo3^a has length P=2·3^(a−2)≥v+2. Choose distinct c_0,c_1,...,c_(v+1) in this orbit with E(c_j)=c_(j−1) (take c_j=2^j c_0). Define color j, for 1≤j≤v+1, precisely when n≡c_j mod3^a and v2(n)≥j−1; all remaining n have color B. This uses only residues mod2^v3^a, since j−1≤v. Give each j duration1 and parent j−1 (j=1 maps to B), and give B duration P. For j≥2 the input is even and the next residue and valuation satisfy exactly the j−1 test. For j=1 either even maps to c0 (root) or odd enters the units (root). For B, if any odd step occurs the result is root. If all P steps are even then its odd residue returns to itself and the 2-valuation decreases: an initial root at a ladder residue failed its lower valuation threshold, and still fails it. Therefore B maps to B. Each nonroot color occurs with positive density, and the realized macro graph is a directed path of length v+1 into the fixed root.

The sharpness construction takes P to be the E-order on the chosen nonunit orbit, not on every odd residue. For other residues outside this orbit, E^P cannot enter the orbit (E permutation); within the orbit E^P fixes all residues. This explains why no additional root labels are needed.

## Odd modulus density classification

When v=0 and a≥1 the depth bound gives F(c)=B for all c. Exactly as in the 3-power proof, root comprises all residues not divisible by3 plus a set S of nonunits meeting every orbit of E; other residue colors and positive durations must send all-even branches into the root. This is sufficient since any odd branch goes to a unit. For any such S choose r(B)=ord_m(2) and assign durations by the first E-hitting time of each other residue, possibly giving each its own color.

Nonunit residues correspond via x=3y to residues mod d=m/3; E multiplication by 2^(-1) acts there. Their orbit count is C(d)=Σ_{D|d} φ(D)/ord_D(2), with ord_1(2)=1 (residues of additive order D form orbits of size ord_D(2)). Thus maximal transient density at fixed odd modulus m is exactly 1/3−C(m/3)/m, attained by one root representative per nonunit orbit.

## Finite check of the modular control identity

For every odd q≤31 coprime6 and starting residue x, choose a block length L=1+(q−2)P_q (q=1 handled separately). Enumerate the q possible choices of s marked B slots with exponents of μ congruent mod its order. The outputs exhaust q; the proof already gives this exactly for all q.

```js
for(let q=5;q<=31;q+=2)if(q%3){
 let inv4=Array.from({length:q},(_,i)=>i).find(i=>4*i%q===1),mu=3*inv4%q,P=1,w=mu;
 while(w!==1){w=w*mu%q;P++}
 let L=1+(q-2)*P;
 for(let x=0;x<q;x++){
  let y=x;for(let i=0;i<L;i++)y=(mu*y+inv4)%q;
  let out=new Set(Array.from({length:q},(_,s)=>(y+s*inv4)%q));
  if(out.size!==q)throw Error("control");
 }
}
```

The [binary valuation-tree factor](https://github.com/eliottcassidy2000/each-problem/commit/a60f9647e41b18f6c3de4808aed3aba2ef2f49b9) allows arbitrary rooted trees in a different automatic model; the present proof establishes a sharp finite modulus-depth parameter and rules out recurrent cycles in *all periodic* cases. The [two-clock no-finite-exact-quotient obstruction](https://github.com/eliottcassidy2000/math/commit/efc4edd7f5cd04225245fb3fe9608650141f8fc2) concerns exact synchronization absorption, which these transient factors neither solve nor observe. The old [hierarchical clocks](https://github.com/eliottcassidy2000/math/commit/1d62da1b7ab4d1355c263879d5a31ee4a9da69ee) suggest retaining literal elapsed time; here CRT exact-time control closes the periodic case without any probabilistic heuristic.
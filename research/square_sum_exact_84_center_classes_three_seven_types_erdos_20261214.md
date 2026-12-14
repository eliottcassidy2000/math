# All three 7-adic types: exact palette densities for 84 center classes

For a fixed center \(C\), a certified palette is a set of root classes modulo a finite modulus such that \(x^2+y^2-2C\) is not a square modulo that modulus for any two members, including equal classes. We extend the [center-23 all-moduli calculation](https://github.com/eliottcassidy2000/math/blob/032027b89df05fbaa7bea078a99ff4d42a8bb9dc/research/square_sum_center23_exact_all_moduli_palette_20261214.md) from 36 classes of centers to 84 classes modulo 9240. This is optimality for **certified palettes**, not for unrestricted independent sets of integer roots.

Assume
\[
 C\equiv23\pmod{24},\qquad C\bmod5\in\{2,3\},\qquad
 C\bmod11\in\{0,1,3,4,5,9\}.
\]
Then the exact supremal certified densities are:

| Center type modulo 7 | Density at the 7-and-remainder stage | All-moduli density | Center classes modulo 9240 |
|---|---:|---:|---:|
| Nonzero square | 228/539 | 4183/5390 | 36 |
| Nonsquare | 30/77 | 597/770 | 36 |
| Zero | 4/11 | 767/990 | 12 |

The squared reciprocal of each density is an upper height coefficient by the [private-leaf transfer](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md). The first column of densities concerns moduli coprime to 30, before restoring 5 and the dyadic–ternary chart.

## Framework and an isolated-set inequality

We may refine a modulus to include 7 and 11 without changing the density of the original pulled-back certificate. Write the odd remainder away from 7 as \(H\), a product of the local conflict graphs at primes at least 11 at their chosen precisions. Use normalized counting measure. By the [all-center expansion theorem](https://github.com/eliottcassidy2000/math/blob/032027b89df05fbaa7bea078a99ff4d42a8bb9dc/research/square_sum_center23_exact_all_moduli_palette_20261214.md), every independent \(S\subset H\) has \(|N(S)|\ge\rho|S|\) for \(\rho=7/4\). The displayed center classes allow an independent set of density \(4/11\) at 11, hence also on \(H\) by lifting. Expansion bounds \(\alpha(H)\le4/11\), so equality holds; write \(\alpha=4/11\).

For any subset \(U\subset H\), let \(I(U)=U\setminus N(U)\). It is independent, its neighbors lie outside \(U\), and \(U\setminus I(U)\) is contained in \(N(U)\). Consequently
\[
                 |N(U)|\ge |U|+(\rho-1)|I(U)|.
\]
This is stronger than counting a perfect conflict matching alone when an independently marked portion is isolated within \(U\).

## Nonsquare center modulo 7

Scale the roots by a unit square root of \(C/3\), so the center is 3 at every 7-adic precision. The outer root-square types are \(0,1,2,4\), of relative masses \(1,2,2,2\) divided by 7. The local comparisons needed for the upper bound are:

- type 0 has a strict self-conflict and conflicts strictly with 1;
- 1 and 2 conflict strictly;
- type 4 has a strict self-conflict;
- between 2 and 4, there is a bijective matching of root fibers at every precision along comparisons \(x^2+y^2=6\), so the square difference is exactly zero. The bijection follows because the two unit square fibers have equal multiplicities and the map on square coordinates is \(X\mapsto6-X\).

Let \(A\) and \(X\) be the projections to \(H\) of selected points in types 0 and 1, with \(a=|A|\), \(x=|X|\). Then \(A\) is independent and anticomplete to \(X\). For any one matched pair of root coordinates in types 2 and 4, let \(Y\) and \(B\) be the selected \(H\)-fibers, with \(b=|B|\). The set \(B\) is independent, and \(Y\) avoids \(N(X\cup B)\). Put \(J=X\cap B\), \(j=|J|\), and \(r=|A\cap J|\). Because \(A\) is anticomplete to \(X\), \(A\cup J\) is independent and \(a+j-r\le\alpha\). Every vertex in \(A\cap J\) is isolated within \(X\cup B\), using both the anticompleteness and independence of \(B\).

The isolated-set inequality gives
\[
 |Y|+b+x\le1+j-(\rho-1)r
          \le1+\alpha-a+(2-\rho)r
          \le1+\alpha-(\rho-1)a.
\]
Average over the matched root coordinates. The total selected mass times seven is at most \(a+2(1+\alpha-(\rho-1)a)\le 2+2\alpha\). Equality is attained by taking every root of square type 1, unrestricted in \(H\), and type 4 only above a largest \(H\)-palette. These two types have no cross-conflict, and type 1 is self-safe. This gives \((2+2\alpha)/7=30/77\).

## Zero center modulo 7

Each of the three unit square types is strictly self-conflicting and strictly conflicts with the central root type 0. Let \(B\) be the largest of their \(H\)-projections, \(b=|B|\). It is independent. The central projection \(A\) avoids \(N(B)\), so \(|A|\le1-\rho b\). We need not decide its internal 7-adic comparisons at any precision. The total selected mass times seven is bounded by \(1+(6-\rho)b\le1+(6-\rho)\alpha=7\alpha\). Equality follows by using a largest \(H\)-palette unrestricted in the 7-coordinate. Thus no gain from the 7-factor survives when \(7\mid C\).

## Restore the peeled primes

The [dyadic self-coupled transfer and 5-peeling](https://github.com/eliottcassidy2000/math/blob/d99443ab904d8fe2eda9e37c2b81054f3a875e49/research/square_sum_dyadic_self_coupled_transfer_and_23_palette_20261214.md) send a density \(b\) away from 2,3,5 to \(13/18+(2/5+b/5)/9\). Inserting \(228/539,30/77,4/11\) gives the table. The center counts are \(2\cdot6\cdot(3,3,1)\).

## Exact check of the new attaining charts

```js
const value11={0:[3,5],1:[4,5],3:[1,4],4:[5,9],5:[3,9],9:[1,3]};
const roots=Array.from({length:77},(_,i)=>i), sq=new Set(roots.map(x=>x*x%77));
const mod=(x,m)=>(x%m+m)%m;
let n=0, tests=0;
for(let C=0;C<77;C++)if(C%7===0||[3,5,6].includes(C%7)){
 const h=value11[C%11];if(!h)continue;
 let A;
 if(C%7===0)A=roots.filter(x=>h.includes(x*x%11));
 else {
  const scale=roots.slice(1,7).find(z=>mod(3*z*z-C,7)===0);
  if(!scale)throw Error("nonsquare scaling");
  const s=scale*scale%7;
  A=roots.filter(x=>x*x%7===s||x*x%7===4*s%7&&h.includes(x*x%11));
 }
 if(A.length!==(C%7?30:28))throw Error("density");
 for(const x of A)for(const y of A){if(sq.has(mod(x*x+y*y-2*C,77)))throw Error("conflict");tests++;}
 n++;
}
if(n!==24||tests!==20904)throw Error(JSON.stringify({n,tests}));
```

## Prime-19 fallback: 70 further center classes

The [sharper zero-fiber expansion theorem](https://github.com/eliottcassidy2000/math/blob/f8056499e05a6997f7a1cc67fe250b26c2fd4ccb/research/square_sum_palette_prime11_indispensable_and_prime19_fallback.md) gives \(\rho=13/6\) on \(H\) when \(C\) is a nonsquare modulo 11, and \(\alpha=6/19\) is attained when \(19\mid C\). In the nonsquare-7 proof, the middle bound \(1+\alpha-a+(2-\rho)r\) is now at most \(1+\alpha-a\), which is even stronger than the \(a/2\) discount required for equality at \((2+2\alpha)/7\). The zero-7 calculation still gives \(\alpha\), since \(1+(6-\rho)\alpha=7\alpha\). The square-7 case gives the already proved \(8/19\) before peeling.

Thus, under the same conditions at 24 and 5, but with a nonsquare center modulo 11 and a zero center modulo 19, all three 7-types are again exact:

| Center type modulo 7 | Density before peeling | All-moduli density | Center classes modulo 175560 |
|---|---:|---:|---:|
| Nonzero square | 8/19 | 1327/1710 | 30 |
| Nonsquare | 50/133 | 9277/11970 | 30 |
| Zero | 6/19 | 147/190 | 10 |

For the new attainments replace the 11-palette by the six roots of \(5,16,17\) modulo 19. For the nonsquare-7 and zero-7 types this gives 50 and 42 roots, respectively, modulo \(7\cdot19=133\). A direct check of all \(3\cdot50^2+42^2=9264\) ordered residue pairs verifies these two constructions.

## Upgrade to all eventually periodic integer banks

The [endpoint local–global theorem at centers 7 mod 8](https://github.com/eliottcassidy2000/math/blob/df686299447d5eb0c3650f4b6b1162cb064a1b1f/research/square_sum_periodic_palettes_integer_lifting_20261214.md) applies to every center class in both tables. An eventually periodic independent set of physical roots has a certified finite refinement of the same density. Thus all six entries are exact also among **eventually periodic integer root banks**. In particular this includes the nonsquare-at-7 values **597/770** and **9277/11970**. The equivalence does not bound nonperiodic banks; the [isolated-port recovery theorem](https://github.com/eliottcassidy2000/math/blob/b5588740e318d61f5b618c6a2c9fdd221868c20f/research/square_sum_fixed_center_large_prime_isolated_ports_20261214.md) exhibits the gap at center 23.

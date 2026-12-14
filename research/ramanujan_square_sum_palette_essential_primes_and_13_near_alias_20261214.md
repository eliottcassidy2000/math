# A square-sum palette needs all five prime coordinates at center 23

**Proved, in the modular certificate model.** Let (C) be a positive center with
`C ≡ 23 (24), C ∈ {2,3} (5), C ∈ {1,2,4} (7)`. The all-moduli density from the [preceding palette theorem](https://github.com/eliottcassidy2000/math/blob/032027b89df05fbaa7bea078a99ff4d42a8bb9dc/research/square_sum_center23_exact_all_moduli_palette_20261214.md), (4183/5390), is attained **exactly** when $C\bmod 11$ is zero or a nonzero square. On each of those 36 center classes, every maximizing certificate must use all of **2, 3, 5, 7, 11**. Each prime omission has a uniform loss even when arbitrarily many other primes and digits are allowed. At (C=23), omitting 11 gives the upper bound
$
 \frac{13}{18}+\frac{1}{45}\left(2+\frac{144}{343}\right)
 =\frac{4183}{5390}-\frac{4/11-2/7}{45}\frac{2}{49}.
$
A sharper center-23 bound that uses the exact 13-adic self-match is derived below. These estimates do not bound unrestricted integer port density. By the independent [local–global refinement](https://github.com/eliottcassidy2000/math/blob/5cfe74ed7a315128e4f0c983a023a38f3218dee3/research/square_sum_center23_periodic_port_banks_local_global_20261214.md), every maximizing *periodic integer* bank at center 23 also needs all five primes in every period: refining its period to a divisor of 184 times itself can add only prime factors 2 and 23, with the 23 exponent only increased if already present. In particular if the original period is odd, a direct argument is needed for 2: an odd-period bank persists in every dyadic fiber. The dyadic conflict graph has a looped root (the self-coupled types of the dyadic chart have nonzero square values). Thus any finite certificate constant in that coordinate already certifies on the odd component, and density at most 5/9 follows. The [large-factor construction](https://github.com/eliottcassidy2000/math/blob/b5588740e318d61f5b618c6a2c9fdd221868c20f/research/square_sum_fixed_center_large_prime_isolated_ports_20261214.md) gives a genuinely larger density in finite integer windows and is not covered by the periodic result.

## A quantitative tensor inequality: retain the cost of crossing a fiber

Write (i(G)=\alpha(G)/|G|); say (G) has expansion (b) if (|N(S)|\ge b|S|) for all independent (S), including the convention that a loop forbids its own vertex. Suppose (G,H) have expansion at least (b,c), respectively, with (c\ge b) and (c\ge1). Then
$
 i(G\times H)\le\frac{1+(c-b)i(G)}{1+c}.
$
To see it, retain the positive term in the proof of [Tóth, Theorem 3, inequality (5)](https://arxiv.org/abs/1112.6172). For independent (P), let (B\subseteq P) be its points with an in-fiber neighbor along (G), let (A=P\setminus B), and let (M=N^G(A)\setminus N_{G\times H}(P)), with (N^G,N^H) denoting coordinatewise neighborhoods. Every (G)-section of (A) is independent. In any (H)-section the sets (B,M) are disjoint and their union is independent: an (H)-neighbor of a point of (M) having a (G)-witness in (P) would make that point of (M) a product neighbor. The two sets (N^G(A)\setminus M) and (N^H(B\cup M)) are disjoint product neighborhoods. Indeed, an intersection would give a product edge from a row witness in (A) to a point of (B) or (M), both impossible. These same arguments hold with loops and use no inequality about off-diagonal edges. Thus
$
 |N(P)|\ge b|A|-|M|+c(|B|+|M|)\ge b|P|+(c-b)|B|.
$
Since (|A|\le i(G)|G\times H|) and (P) is disjoint from its product neighborhood, the claimed inequality follows. The point is that the largest *expansion ratio* is not in general the largest *density*: if its only carrier has low raw density, any large joint construction has to use the pricier direction.

## Apply it inside the 7-adic stack

Use the [dyadic, ternary, and 5-adic reductions](https://github.com/eliottcassidy2000/math/blob/d99443ab904d8fe2eda9e37c2b81054f3a875e49/research/square_sum_dyadic_self_coupled_transfer_and_23_palette_20261214.md). For the remaining product (H) of primes at least 11, the earlier 7-chart proof needs two inputs: expansion at least (7/4) for (H), and an independence density upper bound (d) for (E\times H) in the central 7-adic fiber. It then gives
$
 i(G_7\times H)\le \frac{2}{7}\left(1+\frac{3+d}{7}\right).
$
The negative coefficient of the type-2 projection in that proof is unchanged; only the central budget (d) is replaced. The (E) chart has expansion at least (5/2) uniformly in precision.

The replay below enumerates the strict graph over (\mathbb F_p) (nonzero-square conflicts). Its bounds on neighborhood expansion pass to every (p)-power: strict conflicts lift to complete pairs of residue fibers. Independence density of any product with a (p)-power chart is bounded by that with its strict reduction, by projecting to the first digit with the other coordinates held fixed. The large-prime character bound from the preceding theorem gives `a ≤ 2/7` at (p\ge127): `5(2 sqrt(p)+2) ≤ p−3`. Multiplying by square units reduces the exact finite cases to zero, one square and one nonsquare center.

- If 11 is absent or has a nonsquare center, every remaining prime except possibly 13 has `a ≤ 6/17`. Thus the tensor of these primes with (E) has expansion at least (11/6). At 13, the strict graph always has `a ≤ 4/11`; when that bound is attained (nonsquare centers), its independence density is only (4/13). With (b=7/4,c=11/6) the quantitative inequality gives `d ≤ 80/221 < 4/11`. If 13 is absent or not exceptional, `d ≤ 6/17` suffices. For instance, at (C=2\bmod13) the two root squares 3 and 12 are safe even under the full square test, but their four roots occupy just (4/13) of the chart. The extra primes cannot close this gap, even across arbitrarily high powers.
- At the specific center (23), every remaining prime after removal of 11, *including* 13, has `a ≤ 2/7`, verified for small primes below. Then `d ≤ 2/7`, giving (144/343) for the bound after adjoining 7 and the stated total bound.
- If 11 is favorable, the earlier explicit construction attains the total. Nothing here changes the finite modulus used for attainment.

For completeness, omitting *any* of the first four primes is strictly costly, uniformly in the others. Omitting 2 leaves the ternary (8/9) conflict permutation times the full permutation of the odd remainder, giving density at most (5/9). Omitting 3 leaves all even roots, two self-coupled dyadic classes using an odd palette of density at most (1/2), and the exchanged classes of combined density at most (1/2) within that pair: total at most (3/4). Omitting 5 leaves the (7\times H) bound (228/539) before the dyadic–ternary correction, giving (13/18+(228/539)/9). Omitting 7 leaves the (H) bound (4/11) before adjoining 5, giving (13/18+(2+4/11)/45). In each argument adjoining any of the other missing primes only relaxes the upper-bound problem. In particular, the forbidden-center upper bound also covers moduli omitting 7.

## Sharper at the literal center 23: $d\le53/195$

The [parallel zero-matching argument](https://github.com/eliottcassidy2000/math/blob/f8056499e05a6997f7a1cc67fe250b26c2fd4ccb/research/square_sum_palette_prime11_indispensable_and_prime19_fallback.md) yields a stronger *uniform* fallback than our strict-only argument. Here it can be sharpened for (C=23) itself. At every prime (p\ge17) the expansion ratio (a\le4/15) follows from the center-specific replay below up to 149 and the spectral bound from 151 onward: `11(2 sqrt(p)+2) ≤ 2(p−3)`. At 13 the only two strict supports exceeding (4/15) are `{10}` with neighbor mass 5 and `{0,1}` with neighbor mass 8. Type 10 matches itself at every precision, by taking a root of (2C-u) for each square value (u\equiv10\bmod13) and using matched Hensel signs. Therefore its mass is at most 1 rather than 2 (units of one root fiber). The support `{0,1}` gives (a\le3/11). In fact it has no zero conflicts and realizes that expansion ratio. Thus the 13-power chart has (a\le3/11) and has (i\le3/13) by the same strict census.

The (E) chart also has (a\le1/4). If its only active support is a single nonzero nonresidue, the strict neighborhood already has three full fibers. If the zero fiber is active, its selected fraction within that fiber is at most (11/24), by the one-prime (O) bound; it has three strict neighbor fibers by itself and five if a nonresidue is also active. Counting these gives (a\le1/4) in both zero cases. Now take the 13-power chart as (G), and (E) times all larger odd factors as (H). The tensor expansion bounds are (b=8/3,c=11/4); the quantitative inequality gives `d ≤ 53/195`. If 13 is missing, the bound (4/15) suffices instead. The resulting center-23 omission gap is at least
`(4/11 − 53/195) · 2/(45·49) = 394/4729725`.
It is an upper bound for the 11-free palette, not a claim of attainment.

## Exact replay (78 charts and 42,765 independent supports; 14,570 more center-specific supports)

```js
const primes=Array.from({length:116},(_,i)=>i+11).filter(p=>Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d));
let leaves=0, charts=0, tags13=null;
for(const p of primes) {
 const sq=[...new Set(Array.from({length:p},(_,x)=>x*x%p))], unit=new Set(sq.slice(1)), w=sq.map(x=>x?2:1);
 for(const C of [0,1,Array.from({length:p-1},(_,i)=>i+1).find(x=>!unit.has(x))]){
  charts++;
  const N=sq.map(x=>sq.map((y,j)=>unit.has((x+y-2*C+2*p)%p)?j:-1).filter(j=>j>=0));
  const good=sq.map((_,i)=>i).filter(i=>!N[i].includes(i));
  let alpha=0;
  function go(k,S,n){
   if(k===good.length){leaves++;alpha=Math.max(alpha,n);
    const b=[...new Set(S.flatMap(i=>N[i]))].reduce((a,j)=>a+w[j],0);
    if(7*n>4*b|| (p>=17||p===11&&!unit.has(C)&&C!==0) &&11*n>6*b)throw Error([p,C,S,n,b]);
    {
     const c=(23%p===0?0:unit.has(23%p)?1:2);
     const type=(C===0?0:unit.has(C)?1:2);
     if(p!==11&&c===type&&5*n>2*b)throw Error(['C23',p,C,S,n,b]);
    }
    return;
   }
   go(k+1,S,n);
   const i=good[k]; if(S.every(j=>!N[i].includes(j)))go(k+1,[...S,i],n+w[i]);
  }
  go(0,[],0);
  if(p===13&&!unit.has(C)&&C!==0){if(alpha!==4)throw Error(alpha);tags13={C,alpha};}
 }
}
console.log({charts,leaves,tags13});
```

```js
const bad=[];
let nodes=0;
for(let p=13;p<151;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).some(i=>p%i===0))continue;
 const C=23%p, sq=[...new Set(Array.from({length:p},(_,i)=>i*i%p))], Q=new Set(sq.slice(1)), w=x=>x?2:1;
 const edge=(x,y)=>Q.has((x+y-2*C+2*p)%p), I=sq.filter(x=>!edge(x,x));
 function go(k,S,n) {
  if(k===I.length){
   nodes++;
   if(p===13&&n>3)throw Error(["independence",S,n]);
   const b=sq.filter(y=>S.some(x=>edge(x,y))).reduce((a,x)=>a+w(x),0);
   if(11*n>4*b)bad.push([p,[...S].sort((a,b)=>a-b),n,b]);
   return;
  }
  go(k+1,S,n);
  if(S.every(x=>!edge(x,I[k])))go(k+1,[...S,I[k]],n+w(I[k]));
 }
 go(0,[],0);
}
if(JSON.stringify(bad.sort())!==JSON.stringify([[13,[0,1],3,8],[13,[10],2,5]]))throw Error(JSON.stringify(bad));
console.log({bad,nodes});
```

**Structural dictionary.** Carry-class prescriptions in the [simplicial archive](https://github.com/eliottcassidy2000/math/blob/bc93ed6d8204a2a305c9dc163c0c6fd040748a60/05-knowledge/results/simplicial_carry_fiber_prescription_20261210.md) retain separate fibers until adding creates unavoidable carry inclusions. Here the corresponding test is not a carry identity: the product neighborhoods make it expensive to spend occupancy outside the dominant coordinate. Both distinguish a marginal constraint from actual gluing. The local analogue of a missing coordinate is the [shared-witness atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md): a numerical local tie is only a candidate, not a witness. Next test: compute the sharp density with 11 forbidden, or classify extremizers inside the full 11-chart. The bounds here separate exact attainment from near aliases but do not classify all nonmaximal densities.

# Exact triangle-generator orders in finite solvable quotients: a complete criterion and derived-length trichotomy

26 December 2026. Extends the [finite odd triangle-tariff census and obstruction](https://github.com/eliottcassidy2000/each-problem/commit/d5d52c59e87fc34104b121a185fccc921062b9c8). For **every** triple a,b,c>=2, the triangle presentation admits a finite solvable quotient in which all three named rotations retain exact orders iff the triple is not pairwise coprime. For entirely odd triples the quotient can be chosen of odd order. Moreover the *minimum possible derived length* of an exact-order solvable quotient is explicitly decided and is at most three. This includes nonintegral area tariffs as well as the earlier nine odd signatures.

## 1. Criterion and necessity

Let G=<x,y,z | x^a=y^b=z^c=xyz=1>. Its abelianization is
```
A=(C_a⊕C_b⊕C_c)/<(1,1,1)>,
|A|=abc/lcm(a,b,c).
```
It is trivial precisely when a,b,c are pairwise coprime. A perfect group has trivial image in every solvable group: any quotient remains perfect, while a nontrivial solvable group has nontrivial abelianization. In particular no exact-order solvable quotient exists in that case.

Suppose gcd(a,b)>1 after permuting the orders, and choose primes p|gcd(a,b), q|c. A constructive three-stage cover below produces an exact-order quotient whose order divides
```
p q^p m^(pq)               if a,b,c all odd,
p q^p m^(2pq)              in general,
```
where m is the lcm of the residual nontrivial orders a/p,b/p,c/q and also c when p>2. An empty lcm is 1. The bound is not claimed minimal.

## 2. Two cyclic branch covers and one abelian cover

Start with loops x,y,z around the three punctures of a sphere, whose oriented product is 1. We use the punctured-surface covers before imposing the triangle powers, so the construction itself guarantees those exact powers. A degree-p cyclic cover sends x,y,z to 1,-1,0 in C_p. A puncture whose monodromy has order s lifts to p/s punctures, with local branching order s after filling. This follows directly from the cycle orbits of its monodromy permutation on the p sheets. There are exactly two fully branched punctures, so the compactified cover is again a sphere: Riemann-Hurwitz gives Euler characteristic 2p-2(p-1)=2.

The residual desired orders on its punctures are one a/p, one b/p, and p copies of c. Choose any two of the c punctures (p>=2), and take a cyclic q-cover with those two sent to 1,-1, all others zero. It is again a sphere and the composite degree is pq. The residual orders are:
```
a/p: q copies;
b/p: q copies;
c/q: 2 copies;
c:   (p-2)q copies.
```
Orders 1 may be retained as trivial points or omitted. Each nontrivial packet has at least two members, which is the precise repair of a possible lone prime contribution.

For the first two covers one can even write the actual permutations on p by q sheets (i,j). Put x(i,j)=(i+1,j), y(i,j)=(i-1,j+delta_i), with delta_i=1,-1 at two distinct i and zero elsewhere. Then x and y both have p-cycles, and xy has q-cycles at the two marked i and fixes the remaining sheets. This explicitly realizes the branch packet frequencies; no unrelated rotation-system multiplicities are imported.

Now build one abelian regular cover of the twice-covered punctured sphere. Assign to each puncture a group element of the residual exact order, with sum zero. In a packet of even size, pair opposite elements. In an odd packet of size >=3 of odd order r, use three entries g,g,-2g in C_m (all of exact order r), then opposite pairs. This works because multiplication by 2 is invertible modulo odd r. For arbitrary r instead use C_m^2, taking two coordinate elements of order r and their negative sum; all three again have order r. Use opposite pairs for the other sites. Every group element involved has order dividing m, and the assignments sum to zero **within each named packet**. The relation in the punctured-sphere group is exactly product of the boundary loops, so these labels define a homomorphism to the abelian group. If the image is proper, use its actual image as the deck group.

The final local degrees at each lifted puncture multiply along the three covers: a above x, b above y, c above z. Thus every cycle in the resultant x-monodromy has length a, every y-cycle length b, every z-cycle length c. The monodromy permutations factor through the stated triangle presentation and retain all three exact orders. The image embeds into the iterated wreath product of the final abelian deck group, C_q and C_p: choose base-sheet names and identify each fiber with its lower-level regular cover, so any permutation is a base shift plus permitted fiber shifts. Hence it is solvable of derived length <=3, with the order bound above (in the odd case its order is odd). This proof gives an actual finite quotient by an explicit tower of puncture monodromies, not a limit or mere independent local cyclic groups.

For entirely odd a,b,c, every non-pairwise-coprime triple now gives an odd-order solvable image. Conversely every finite odd group is solvable by the [odd-order theorem](https://msp.org/pjm/1963/13-3/pjm-v13-n3-p.pdf), so pairwise coprime orders are impossible in an odd quotient. Every odd group acts by left translations on a tournament formed by choosing one element of each inverse pair in the group, hence these are literal possible rotation order triples in tournament automorphism subgroups. No claim is made that the particular surface embedding uses the tournament's complete underlying graph.

## 3. Exact abelian and metabelian tests

For i indexing a,b,c, write
```
a_i: generator order,
alpha_i=gcd(a_i,lcm(other two orders)),
B=|A|=abc/lcm(a,b,c),
b_i=a_i/alpha_i,
m_i=B/alpha_i.
```
The image order of generator i in A is alpha_i: a multiple n of the coordinate vector dies exactly when it is congruent to a multiple of lcm(other two) modulo a_i. Thus A itself preserves the named orders iff every b_i=1. In that case the minimal derived length is one (nontrivial abelian).

The precise **metabelian** criterion is:
```
for every i, either b_i=1 or m_i>=2.
```
To prove it, take the full abelianization cover of the three-punctured sphere (degree B, group A), then add the lifted triangle-power relations. This is the derived subgroup G': at each original puncture the monodromy in A has order alpha_i, giving m_i punctures of residual cone order b_i, and the lifted power becomes exactly the b_i-th power of the lifted loop. The compactified orientable surface has some genus g, and the standard surface-puncture presentation has handle commutators followed by the product of boundary loops. Its abelianization is therefore
```
(G')^ab = Z^(2g) ⊕ ( ⊕_(i,l=1..m_i) C_(b_i) ) / <(1,...,1)>.
```
This presentation also follows by choosing a spanning tree and polygon in the finite punctured-surface cover before adding the relations. It gives the order of every individual lifted puncture in G'/G''.

For every prime, only a **unique largest** valuation among a,b,c can survive in a residual b_i: the other valuations are completely absorbed by alpha_i. Consequently nontrivial b_i are pairwise coprime. A lifted cyclic cone of order b_i>1 retains its full order in (G')^ab exactly when m_i>=2, by the same gcd/lcm computation applied to the residual cyclic factors. If m_i=1, its prime factors are unique to that single cyclic summand and all of that cone is killed in the abelianization. Any metabelian quotient kills G'', so in this case no such quotient preserves the corresponding original order.

If every nontrivial residual cone has multiplicity >=2, every original generator has its exact order in G/G''. This group may be infinite, but G'/G'' is finitely generated abelian. Choose an integer multiplier L divisible by its torsion exponent, and quotient G/G'' by the characteristic subgroup L(G'/G''). The resulting group is finite metabelian and the finite-order lifted puncture elements inject (multiplication by L is zero on the torsion summand). The original generator order is the product alpha_i*b_i=a_i. In the odd case A and every residual torsion order are odd, so L can be chosen odd (at least three), making the resulting finite group odd. This proves sufficiency.

Combining the two tests and the three-stage construction:
- B=1: no finite solvable exact-order quotient.
- all b_i=1: minimum derived length 1.
- otherwise all residual nontrivial m_i>=2: minimum derived length 2.
- otherwise B>1: minimum derived length 3.

For example the odd signatures (3,5,7),(3,3,3),(3,3,5),(3,5,9) realize the four distinct cases. In (3,5,9), B=3, alpha=(3,1,3), residual orders=(1,5,3), multiplicities=(1,3,1). The lone lifted order-three cone forbids *every* metabelian quotient preserving order 9, while the three-stage construction gives an odd solvable exact-order quotient. Thus the length-three upper bound is sharp. This is stronger than a parity-only Hurwitz barrier.

## 4. Finite arithmetic classification replay

The formulas, checked over all sorted triples 2<=a<=b<=c<=40, give 2,518 impossible, 166 abelian, 3,530 strictly metabelian, and 4,446 requiring length three. Among the 1,330 all-odd triples the counts are respectively 552,39,408,331. These finite counts are consequences of the proved all-order criterion, not its evidence or a finite cutoff.

```js
let gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
let hist={},histOdd={};
for(let a=2;a<=40;a++)for(let b=a;b<=40;b++)for(let c=b;c<=40;c++){
 let ar=[a,b,c],B=a*b*c/lcm(lcm(a,b),c),
 alpha=ar.map((x,i)=>gcd(x,lcm(ar[(i+1)%3],ar[(i+2)%3]))),
 residual=ar.map((x,i)=>x/alpha[i]),m=alpha.map(x=>B/x);
 if(m.some(x=>!Number.isInteger(x)))throw Error("lift degree");
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)if(gcd(residual[i],residual[j])!==1)throw Error("residual prime support");
 let d=B===1?0:residual.every(x=>x===1)?1:residual.every((x,i)=>x===1||m[i]>=2)?2:3;
 hist[d]=(hist[d]||0)+1;if(ar.every(x=>x%2))histOdd[d]=(histOdd[d]||0)+1;
}
console.log(hist,histOdd);
```

## 5. Archive comparison

The [March S90ba triplets source](https://github.com/eliottcassidy2000/math/commit/308009a63340bb84d4af6bb7db4b015ab0e060c1) uses the correct reciprocal-angle curvature test but conflates even rotational groups and possible tournament automorphism groups in its prose. The present criterion preserves the named elements and exact orders with oddness checked separately. The [odd-area tariff census](https://github.com/eliottcassidy2000/each-problem/commit/d5d52c59e87fc34104b121a185fccc921062b9c8) had explicit finite models only for its nine odd integer-tariff cases. Here the branch-multiplicity repair applies even when the tariff is not integral. The [genus-46 translation invariant Paley construction](https://github.com/eliottcassidy2000/each-problem/commit/450de6ad396c3c92afc00f244d2b32cc7bcbdd21) has the different problem of finding a rotation system on a specific complete graph; quotient existence does not solve that rotation-system problem.

For prime-power signatures the construction can choose p=q and final labels in a p-power group, yielding an exact finite p-group. For mixed primes, no minimal group order is asserted. The finite solvable length classification is a group-action theorem, not a proof of Hamilton-count, Collatz or Gilbreath conjectures.

# The 3–4–5 odd-square shell encodes the 9/16 packet slope

This starts from the repo's [exact 12→16/17/18 handoff](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/metagraph_line_ports_square_sum_moore_trade_20261208.md), its [leaf-only versus full-prefix atlas](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/square_sum_cube_defect_packets_20261204/README.md), and the September [same-bracket doubling criterion](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/decoder_prime_square_20260925.md). The source exponents are from [Henriksson v1, §§2–5](https://hexagonmath.org/pdf/2612.03876v1). New here is an exact decoder between the top-square edges in a marked Pythagorean shell and the count/scale ratio in the Euler packet test.

## 1. A doubling escape is literally an internal reflection edge

Let L<U be odd squares, and color vertices in (L,U] as inside the shell. Keep only pairs summing to U, with the smaller endpoint named. Then
```
n admits a nontrivial multiple in (L,U]
  iff 2n<U
  iff n is the smaller endpoint of an edge {n,U−n} internal to the shell.
```
Indeed doubling is the least nontrivial multiple, equality is impossible as U is odd, and the reflected endpoint lies strictly above n. Conversely any internal edge has a smaller endpoint below U/2. This is a bijection including the prime mark; it does not assert that the reflected endpoint must also be prime.

For consecutive odd squares the internal-edge count is max(0, (U−1)/2−L). At shells (1,9] and (9,25] the two edge lists are
```
square 9:   2–7, 3–6, 4–5
square 25: 10–15, 11–14, 12–13
```
The prime marks on their smaller ends are exactly {2,3,11}. For U=(2m+1)² and L=(2m−1)², the quantity 2(L+1)−U is 4m²−12m+3, positive from m=3 on. Thus no later internal top-square edge can carry a new prime mark. This places the historical prime set directly on a square-sum edge ledger, rather than using the primes as independent coincidences.

## 2. The packet inequality is the nonempty-edge test; three edges select 3–4–5

For any Pythagorean triple (a,b,c) with odd a,c and even b, mark L=a², U=c², and write B=U−L=b² for the band width. Then the signed internal-edge count is
```
E_raw = (U−1)/2−L = (b²−a²−1)/2.
```
When the count is positive, call it E. The packet test “two selected primes exceed the cutoff” at scales N^B and N^U is 2B>U. That is exactly the nonempty-internal-edge test in this shell: U−2L≡7 mod 8, so if positive it is at least 7 and the shell already has E≥3. The packet slope is
```
L/B = 1−(2E+1)/B.
```
Thus keeping the shell width and internal edges is enough to recover the slope, and dropping those marks loses it. The occurrence of 9/16 is specifically E=3 and B=16. In fact **three internal top-square edges uniquely select (3,4,5)** among all such triples: E=3 gives (b−a)(b+a)=7, hence a=3 and b=4. There is also no other consecutive-odd-shell Pythagorean example passing 2B>U: consecutiveness gives c=a+2, hence a=m²−1, b=2m, c=m²+1, m even, and b>a fails for all m≥4.

For the selected shell old labels stop at floor(25/2)=12. The interior reflection edges are 10–15, 11–14, 12–13. The boundary edge at the Pythagorean width is instead **9–16**: its small endpoint is exactly L, not a resident of the open shell. The next complementary offsets give **8–17 and 7–18**. Skipping 13–15 and taking just these three cross-shell edges therefore gives the historical leaf-only experiment, not a full-prefix extension. The numerical triple 3,4,5 is retained but its first two ancestral components exchange sizes when one now counts edges.

In Henriksson's instance N^L is the negative-prime count and N^B the location; the remaining analytic conditions (including lower occupancy and the 3/5 repair norm) are not supplied by connectivity. Here the two additional arithmetic inequalities do hold: 9<(4/5)16 and 9<(3/5)16. The shell decoder is an exact parameter comparison, not a proof about the distribution of the repair primes.

## 3. Converting edges back to nodes exposes a directed trace

The leaf-only graph has ancestral edge counts 4,3,5. Take line graphs of those three components, so each edge is now literally a node. With the size order 3,4,5 restored, the result is P₃, a triangle with a pendant vertex, and P₅. The triangle consists of the old edge 2–7 and the edges 7–9 and 7–18, named by their common endpoint 7; the pendant node is 9–16. This distinguishes the new object from the old P₃⊔P₄⊔P₅ even though the count triple is conserved. More strongly, orient that line-graph triangle cyclically, and orient the bridges arbitrarily. For the directed adjacency A the walk determinant is det(I−XA)=1−X³ and tr(A^k)=3 when 3|k, zero otherwise. For any orientation of the old forest, the determinant is 1 and all positive power traces are zero. A transitive orientation of the new triangle would also erase the trace, so the directed marking matters.

This is the same finite return formula det(I−XC_d)=1−X^d for a directed cycle used at t=0 in the [orthogonal Euler port companion](https://github.com/eliottcassidy2000/math/blob/fe9ece5fab9b30a651f333f9f67192471a95cf6d/research/heraclitus-henriksson-25-port-aliquot-square-blindness-constant-ledger.md), with different cycle length. It is an actual matrix-operation bridge between the node/edge experiment and a local Euler factor, not an identification with the global zeta zeros. Marking the directed triangle in a larger tournament completion must retain the same local submatrix; otherwise extra walks can change every trace.

The numerical replay tests the two shell classifications over 260 triples and the three cross-shell leaves; the algebra above covers all triples. To use the code, run the block as a JavaScript function body.

```js
const isq=n=>Math.floor(Math.sqrt(n))**2===n;
let triples=0, withThree=[], consecutivePass=[];
for(let a=1;a<=499;a+=2)for(let b=2;b<=500;b+=2){
 const U=a*a+b*b,c=Math.floor(Math.sqrt(U));if(c*c!==U)continue;
 const L=a*a,E=Math.max(0,(U-1)/2-L);
 const actual=Array.from({length:Math.max(0,(U-1)/2-L)},(_,i)=>L+1+i).filter(x=>U-x>x&&U-x>L).length;
 if(actual!==E||(E>0)!==(2*b*b>U))throw Error([a,b,c]);
 if(E===3)withThree.push([a,b,c]);
 if(c===a+2&&2*b*b>U)consecutivePass.push([a,b,c]);
 triples++;
}
const edges=(V)=>V.flatMap((x,i)=>V.slice(i+1).filter(y=>isq(x+y)).map(y=>[x,y]));
const old=Array.from({length:12},(_,i)=>i+1);
const newEdges=edges([...old,16,17,18]).filter(e=>e[1]>12);
return {triples,withThree,consecutivePass,newEdges};
```

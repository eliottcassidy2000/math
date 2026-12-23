# Compress the pentagon harmonic obstruction to five prime coordinates: clock 6006

The prior [ten-prime cardinality chart](https://github.com/eliottcassidy2000/math/commit/2f4adeaac23ec141a965815769f3a298b82a0c4b) used one private variable per vertex and one central bit per nonedge. By allowing multiple private labels and sharing a central conflict bit along a star, the same C5 stable-set projection fits a clock of order **6006=2·3·7·11·13**. This is a much smaller explicit arithmetic tensor geometry example.

Label the conflict graph (complement of the desired C5 compatibility graph) as the cycle 0−1−2−3−4−0. Use two central logical bits c,d (on primes 2,3) and three private coordinates A,B,C (on primes 7,11,13), with baseline private label zero. A has labels1 for vertex0 and2 for vertex1; B labels1 for vertex2 and2 for vertex3; C label1 for vertex4. Each event requires its named private label and one central-bit condition:

* vertex0: A=1,d=1;
* vertex1: A=2,c=0;
* vertex2: B=1,c=1;
* vertex3: B=2,d=1;
* vertex4: C=1,d=0.

The conflict edges 01 and23 are realized by the two labels on the same private coordinate. Edge12 uses opposite c values, and edges34,40 use opposite d values. No other pair conflicts. Thus compatible event subsets are exactly cliques of the complementary C5.

## Arithmetic threshold and face

Set K=154, so N/K=39. Allowed maximal divisor products are two central primes (6), or one private prime and at most one central prime (largest 13·3=39). No private plus both central (smallest 7·6=42), and no two private primes (smallest77). Therefore the prior rational low-harmonic divisor theorem gives precisely the function space central-only plus, for each private coordinate, functions of its label and at most one central digit. Restrict central labels to two representatives and private labels to the named 3,3,2 representatives respectively. This restriction has the form central baseline plus sum, over the three private coordinates and nonzero named labels, of label indicator times an affine function of c,d bits.

Force zero when all three private coordinates have the baseline label. Force zero on a named single-activation test whenever its one required central bit is not met. An affine function of c,d supported on one specified bit condition must be a constant times that bit's indicator (the coefficient of the other variable vanishes by evaluating both values at a forbidden bit). Hence the projected zero face is exactly f=Σ_i w_i1_(E_i), w_i≥0, with Σ over any compatible set ≤1. As before this is exactly C5's clique relaxation, binary restriction corresponding to stable sets. Every feasible rational w has an extension to the full residues: map central labels to logical bits and leave unlisted private labels inactive. This lies in the actual allowed-period space. Thus gray sum optimum 5/2, binary optimum2. All exact, with K=154 and only 6006 cells.

## Minimality within this five-coordinate chart

For two central primes p<q, three private primes u<v<w, the required cardinality threshold exists iff
max(pq,wq)<min(upq,uv).
Necessity wq<uv≤uw gives q<u, so the central primes must be the first two in the increasing five-prime list. Sufficiently many private labels require primes≥3, automatic. Enumerating distinct prime quintuple products ≤6006 leaves just eight possibilities; exact inspection establishes that 6006 is the least feasible one.

```js
let ps=[];for(let i=2;i<100;i++)if(ps.every(p=>p*p>i||i%p))ps.push(i);
let best=6006,found=[],checks=0;
for(let a=0;a<ps.length;a++)for(let b=a+1;b<ps.length;b++)
for(let c=b+1;c<ps.length;c++)for(let d=c+1;d<ps.length;d++)
for(let e=d+1;e<ps.length;e++){
 let [p,q,u,v,w]=[a,b,c,d,e].map(i=>ps[i]),N=p*q*u*v*w;
 if(N>best)break;checks++;
 let A=Math.max(p*q,w*q),B=Math.min(u*p*q,u*v);
 if(A<B){if(N<best)throw Error("smaller chart");found.push([N,A,B])}
}
if(checks!==8||JSON.stringify(found)!=="[[6006,39,42]]")throw Error("replay");
```

The search bank <100 is sufficient because the largest prime in a five-prime product≤6006 is ≤6006/(2·3·5·7)<29. We do not claim globally smallest N realizing a pentagon face across all possible arithmetic charts (105 already gives a different nonintegrality witness). Within the present event construction at least three private coordinates are needed because grouping vertices by incompatible private labels is a proper coloring of the desired C5, which has chromatic number3. One central variable cannot cover the surviving conflicts: if each vertex in an event has a required central label, all edges of the connected compatibility C5 require equal central labels, making the cross-private conflicts impossible; in this grouping every vertex has a cross-private conflict. With two central bits, the construction above attains the five-coordinate architecture.

Roots: Mac Lane pentagon identity, 2×3×5/30 mixed cyclotomic carriers, prior prime sandwiches and 600+6 type numeric echoes. Here 6006 is a product clock, not an Erdős problem number. The actual prime-gap Fourier phase hypothesis remains unproved.

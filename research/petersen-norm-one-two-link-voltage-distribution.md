# Two physical links in the norm-one Fermat quotient

Atlas intake: [one-link voltage and Fermat coprimality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/norm-one-circuit-voltage-and-fermat-coprimality.md), [geometric five-torsion fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-singer-cycle-geometric-torsion-fibers.md), and the [common-frame subgroup quotient test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/tournament-matrix-tensor-holonomy/subgroup-quotient-test.md). Use the [one-link construction](https://github.com/eliottcassidy2000/math/commit/55f25f679521c457925cf86a6dcbaaa7ed2c1895), not the Singer cycle or the quotient by scalars: these are different motions on the same vectors.

Let q≥4 be even, m=q+1, n=q−1, and L=(n−1)/2. In the determinant-one graph with entire scalar cliques, quotient by the order-m norm-one torus. Choose a single orientation for each undirected quotient Hamilton circuit. Mark exactly two of its links physical (nonzero voltage), and use scalar links (voltage zero) for the others. For total voltage s in Z/m, the exact number of these decorated quotient Hamilton circuits is
```
s ≠ 0:  L² (n−2)!
s = 0:  (m−1) L(L−1) (n−3)!
```
This is a fiber-by-fiber count, for any choice of the reference orientation. A lift has gcd(m,s) circuits; hence for each proper divisor d of m the number of these decorated lifts with d circuits is L² (n−2)! φ(m/d). In particular the number of connected lifts is
```
((q−2)/2)² (q−3)! φ(q+1).
```
This is exactly (q−2)/2 times the one-physical-link count. At q=4, it gives the other four five-scalar-edge Petersen circuits. At q=8 it gives 6,480 invariant Hamilton circuits; another 2,160 decorated lifts have three components, and 1,152 have nine. Those are full scalar-clique hosts, not the cap-two book hosts.

## Why all nonzero totals have the same count

Choose a generator g of the norm-one torus. For any nonzero shift a, the allowable undirected pairs of scalar levels are a near-perfect matching M_a: x and y pair when xy is the reciprocal of det(1,g^a). The only omitted scalar level is the square root of that reciprocal. In F_(q²), a fixed alternating determinant is a nonzero F_q multiple of x y^q+x^q y. Thus det(1,g^a) is proportional to g^a+g^(−a). This trace specifies the unordered pair of roots of X²−trace·X+1, so M_a=M_b iff b=±a; otherwise the matchings are disjoint as sets of edges and omit different levels.

An ordered pair of distinct edges of the same matching has L(L−1) possibilities, all disjoint in vertices. For different matchings there are L² ordered pairs of edges, of which exactly n−2 share a vertex (one per common covered level). A fixed disjoint pair of edges of K_n belongs to 2(n−3)! undirected Hamilton circuits, and an incident pair to (n−3)!; contract the path components, with independent orientations for disjoint edges. These counts also cover n=3, where the disjoint pair case never occurs.

For s≠0 there are m−2=n ordered pairs of nonzero voltages (a,b) with a+b=s. Exactly one uses the same matching, namely a=b=s/2. Here b=−a is excluded since s≠0; division by two is valid since m is odd. Sum the two edge-pair contributions and divide by two to forget the order of the two designated links:
```
(n−3)! [ 2L(L−1) + (n−1)(2L²−(n−2)) ] / 2 = L²(n−2)!.
```
When s=0 every pair has b=−a; all m−1 ordered voltage pairs use the same matching. The identical division gives the zero count. Signs are always taken relative to the chosen orientation of the quotient circuit; eligibility of a pair does not depend on that sign. Thus even an orientation change does not bias a nonzero phase. Forgetting the phase *does* erase the result that a nonzero sum need not generate a composite torus.

This is a second exact Fermat totient observer, not a new test of how often q+1 is prime. In particular treating the two inserted moves as independent on the same incidence set would miss the diagonal near-matching correction, even though it cancels uniformly for nonzero totals.

## Tiny-field direct replay (not using the counting formulas)

```js
function run(q,poly){
 const Q=q*q,n=q-1,m=q+1;
 function mul(x,y){let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&Q)x^=poly;}return z;}
 const pow=(x,j)=>{let z=1;while(j){if(j&1)z=mul(z,x);x=mul(x,x);j>>=1;}return z;};
 const gen=Array.from({length:Q-2},(_,i)=>i+2).find(x=>new Set(Array.from({length:Q-1},(_,j)=>pow(x,j))).size===Q-1);
 if(!gen)throw Error("field");
 const lev=Array.from({length:n},(_,i)=>pow(gen,m*i)), g=pow(gen,n);
 const D=lev.map((a,i)=>lev.map((b,j)=>i===j?[]:Array.from({length:m-1},(_,k)=>k+1)
   .filter(d=>{const x=pow(g,d);return mul(mul(a,b),x^pow(x,q))===1;})));
 const h=Array(m).fill(0);
 function circuit(P,unused){
   if(!unused.length){
     if(P[1]>P.at(-1))return;
     const E=P.map((x,i)=>D[x][P[(i+1)%n]]);
     for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(const a of E[i])for(const b of E[j])h[(a+b)%m]++;
   }else for(const x of unused)circuit(P.concat(x),unused.filter(z=>z!==x));
 }
 circuit([0],lev.slice(1).map((_,i)=>i+1));return h;
}
if(run(4,0x13).join()!=="0,1,1,1,1"||
   run(8,0x43).join()!=="1152,1080,1080,1080,1080,1080,1080,1080,1080")throw Error("voltage census");
```

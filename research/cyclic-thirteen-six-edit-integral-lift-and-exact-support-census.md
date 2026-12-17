# The six-edit ternary frieze lift is already integral

For the cyclic 13-tournament with forward steps {1,3,7,8,9,11}, [Kaczynski's second-digit result](https://github.com/eliottcassidy2000/math/blob/e2c2d762e3d6991f4c4e111c8e02ce7358a49982/research/cyclic-thirteen-sparse-second-digit-frieze-repair.md) proves that six changed upper-triangular entries are necessary and sufficient mod 9 to preserve the three-plane rank seen mod 3. [Euler's joint support](https://github.com/eliottcassidy2000/math/blob/26c0a6c769c2319080e6690f0a9ae8e2d957bcde/research/cyclic-thirteen-joint-sparse-frieze-repair.md) also lifts at 13. No literal ±1 constraint is imposed on modified entries.

## All ternary digits, on the same six edges

Take the same six edges (0,2), (1,7), (3,9), (4,12), (6,11), (8,10). Add the actual integers **+3,+3,+3,−3,+3,+3** to the corresponding signed entries, subtracting them on the transpose. The resulting integer alternating matrix B has **rank six over ℚ**. Every principal eight-Pfaffian is zero, and its leading six-Pfaffian is 2. Thus it has exactly three unit alternating planes over every ℤ/3^e. In particular, the infinite string of ternary leading digits 2 on the fourth edge just represents −3, not a growing list of additional edge edits.

For any prescribed exponent e≥2, all minimum six-edge ternary repairs are the **13 translates** of this one, including their coefficients. To verify the mod-9 base case, restrict each candidate edge to the named mod-3 kernel as in the earlier proof. Enumerate triples of distinct edges with either nonzero ternary coefficient: there are 608,608. Store their syndromes, and for each triple look up its target complement, accepting only when all three edges of the first triple precede all three of the second one. This finds exactly 13 solutions, each a matching, each with one coefficient vector. The shifts of the displayed matching already supply 13 different solutions. At 13 the parallel pair enumeration finds 195 two-edge repairs mod 169, all disjoint pairs, in 15 translation orbits.

For uniqueness at later ternary digits, the six restrictions of edge forms to the mod-3 kernel are linearly independent. If two repairs agree modulo 3^k, their next-digit difference must restrict to zero on that kernel: eliminate the six unit pivots, or choose lifts of both kernel arguments killed modulo 3^k. Independence kills the difference on the support. This proves uniqueness at every exponent by induction. Existence is supplied by the rank-six integral lift itself.

## Exact checks

```python
from itertools import combinations
D={1,3,7,8,9,11}
A=[[0 if i==j else (1 if (j-i)%13 in D else -1)
    for j in range(13)] for i in range(13)]
L=[(0,2),(1,7),(3,9),(4,12),(6,11),(8,10)]
for (i,j),v in zip(L,[3,3,3,-3,3,3]):
    A[i][j]+=v; A[j][i]-=v
def pf(V):
    if not V: return 1
    return sum((-1)**(j+1)*A[V[0]][V[j]]*pf(V[1:j]+V[j+1:])
               for j in range(1,len(V)))
assert pf(tuple(range(6)))==2
assert all(pf(V)==0 for V in combinations(range(13),8))
```

For the kernel checks, reuse `data(p)` in the [earlier replay](https://github.com/eliottcassidy2000/math/blob/e2c2d762e3d6991f4c4e111c8e02ce7358a49982/research/cyclic-thirteen-sparse-second-digit-frieze-repair.md). In its lexicographic wedge coordinates (zero-based), positions 1,2,4,5,7,11 give a nonsingular minor of the six restricted edge forms at 3. For 13 the six restrictions, in edge order, are (3,5,2), (9,10,3), (3,4,8), (0,2,4), (2,0,3), (8,10,0), spanning all three kernel-wedge coordinates.

## A genuine height cost for doing both primes

The six marks suffice simultaneously for any finite ternary and 13-adic precisions by CRT, using the full-span repair at 13. But no *single fixed rational rank-six matrix with integral entries* can preserve the first 13-adic digits: those digits already have rank ten. More quantitatively, if a six-edge integer correction keeps the 13-adic first digit and works modulo 3^e, e≥2, every changed coefficient is 0 modulo 13 and congruent to its unique ±3 value modulo 3^e. None equals that ±3, hence each actual nonzero correction has magnitude at least 3^e−3. The support budget stays six while the integer height budget diverges.

## Census code (append after the earlier data(p) definition)

```js
const Q=data(3),N=2**21,T=Q.target;
function pack(v){return v.reduce(([a,b],x,i)=>[a+(x===1?2**i:0),b+(x===2?2**i:0)],[0,0]);}
const add3=([a,b],[c,d])=>[(a&~(c|d))|(c&~(a|b))|(b&d),(b&~(c|d))|(d&~(a|b))|(a&c)];
const A=Q.E.flatMap(({v})=>{const [a,b]=pack(v);return [[a,b],[b,a]];});
const [tx,ty]=pack(T), S=new Map();
function visit(f){
 for(let i=0;i<78;i++)for(let j=i+1;j<78;j++)for(let k=j+1;k<78;k++)
  for(let a=2*i;a<=2*i+1;a++)for(let b=2*j;b<=2*j+1;b++)
   for(let c=2*k;c<=2*k+1;c++)f(a,b,c,add3(add3(A[a],A[b]),A[c]));
}
visit((a,b,c,[x,y])=>{const key=x+y*N;if(!S.has(key))S.set(key,[]);S.get(key).push([a,b,c]);});
let count=0, matches=0;
visit((a,b,c,[x,y])=>{const [u,v]=add3([tx,ty],[y,x]);
 for(const X of S.get(u+v*N)??[])if((c>>1)<(X[0]>>1)){
  count++; const V=[a,b,c,...X].flatMap(q=>Q.E[q>>1].ij);
  matches+=+(new Set(V).size===12);
 }
});
const H=data(13);let pairs=0,disjoint=0;
for(let i=0;i<78;i++)for(let j=i+1;j<78;j++)for(let a=1;a<13;a++)for(let b=1;b<13;b++)
 if(H.target.every((x,k)=>(a*H.E[i].v[k]+b*H.E[j].v[k])%13===x)){
  pairs++;disjoint+=+(new Set([...H.E[i].ij,...H.E[j].ij]).size===4);
 }
if(count!==13||matches!==13||pairs!==195||disjoint!==195)throw Error("census");
```

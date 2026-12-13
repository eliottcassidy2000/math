# The fifteen as two motions: arithmetic cuts and cellular clocks

Start with the atlas's [Ogg/Mazur marked observers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/first25-ogg-mazur-petersen-marked-operators.md), [physical odd return](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md), [curvature and duality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md), and the [78,557 order-cover register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/number-theory/sierpinski-78557-smooth-period-obstruction.md).

## One cycle, five triangles, and exactly five physical agreements

On the fifteen nonzero vectors of F4² use a linear identification with F16. Multiplication R by a generator of F16* is a single 15-cycle, and T=R^5 multiplies by a generator of F4*, making the five triangle rotations. The five fibers are the residue classes of a cycle index modulo 5. Separately, [the physical Petersen line graph](https://github.com/eliottcassidy2000/math/commit/c0ba62490742b48a665217b8a39834ff1373f73e) has adjacency det(x,y)=1 in an appropriate F4 frame. The Singer rotation R is **not** this adjacency: since R commutes with every F4-scalar, det(cx,R(cx))=c² det(x,Rx); the latter determinant is nonzero since R advances to a different projective line. Squaring bijects the three nonzero scalars, so there is exactly one physical agreement in each source triple: precisely **5 of the 15 edges** of the full rotation are physical. This differs even from the [one-seam repair of one physical base pentagon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/petersen-global-seam-repair.md): that repair keeps 13 physical edges of its 15-cycle, because a parity-changing three-letter permutation relative to the old matching is a transposition and fixes one of its three pairs.

## Ogg and Mazur partition sizes are not simultaneously cheap

Use three colors of sizes 6,5,4, the size multiset of the Ogg level and Mazur 2-rank partitions in the atlas. Assignments here are completely free: no canonical assignment of named primes or torsion groups is assumed. Let h be the number of indices where the color changes under R and v the number where it changes under T. The exact Pareto frontier (minimize both) is:

| changes on the 15-cycle h | changes on the five triangles v | labeled assignments |
|---:|---:|---:|
| 3 | 14 | 30 |
| 4 | 13 | 60 |
| 5 | 10 | 90 |
| 6 | 8 | 30 |
| 7 | 6 | 60 |
| 8 | 4 | 30 |
| 9 | 2 | 30 |

In particular a best three-run coloring of the complete cycle makes four triangles rainbow and the fifth split, hence v=14. A best coloring on the triangles uses four constant triples and a single split 5-color/4-color triple; the joint minimum at that extreme is h=9, not h=3. The middle points and equality counts are from the exact enumeration below. The result is the **same** for any one-seam repaired 15-cycle whose fifth step runs through the projective fibers, since its marked steps are the same abstract (R,R⁵) pair. It does not identify the two arithmetic partitions or show that any specific arithmetic labeling optimizes. The older 7+4+4 involution-centralizer palette is a different constraint.

## Actual Sierpiński and ternary clocks

On F2 color amplitudes, use the one-sided Pascal update 1+R, rather than identifying a color class with a congruence cover. Its n-step kernel has coefficients binom(n,j) mod 2 before wrap, yielding the Pascal/Sierpiński pattern via (1+R)^(2^k)=1+R^(2^k). Replacing R by T preserves the update formula but not its observed clock. The stable ranks are 14 vs 10, since 1+shift has kernel the constants on its cycles and the odd-order shifts are semisimple over F2. After the first update the exact operator periods are 15 and 3, respectively. All nonzero eigenvalues for R lie in F16*, and if u has exact order 5, then 1+u has neither order 1, 3 nor 5: order 3 contradicts u∉F4, and (1+u)^5=1 would give u⁴+u+1=0, incompatible with u⁴+u³+u²+u+1=0. For T the only nontrivial eigenvalues have order 3 and 1+u=u² on that sector. No dyadic time can send the generator R to T even up to inverse: gcd(2^k,15)=1 while gcd(5,15)=5.

Over F3 the same port distinction becomes a nilpotence distinction. On a pure cycle of length 3^a, 1−S has exact nilpotence index 3^a: its group algebra is F3[x]/((x−1)^(3^a)). On a cycle of length m·3^a with 3 not dividing m, the nilpotent sector still has dimension and index 3^a, but the complementary sector is invertible. This gives literal 3,9,27 growth of nilpotence depth, not Collatz descent. At length 15 the fifth-step shift gives five 3-cycles hence five nilpotent blocks; the generator gives only one such block and a 12-dimensional invertible sector.

The real 78,557 cover is a different union of signed residue selectors, with modulus 36=4·9. The archived seven congruence classes cover 23 residues once and 13 residues twice; every prime is indispensable in that particular cover (private exponent representatives, by primes 3,5,7,13,19,37,73: 0,5,7,11,15,27,3). This keeps the actual 9-clock and 36-register without assuming that a Pascal mask proves minimality or primality.

## Geometric and tournament checks

For regular Schläfli symbols the Euclidean locus gives (3,6),(4,4),(6,3); positive curvature gives (3,3),(3,4),(4,3),(3,5),(5,3). The 1+2+2 dual-orbit decomposition is literal on the five spherical symbols. This does not turn a 3-regular graph into a Platonic skeleton: the degree-three diameter-two Moore graph is the **10-vertex** Petersen graph; the **15** here counts edges, and the edge line graph is 4-regular. Its five marked triangles come from projective fibers, not from Moore degree. In the [order-four spine archive](https://github.com/eliottcassidy2000/math/commit/2f0a56be), converse combined with spine reversal acts on the three free chord marks by swapping the first and third. It fixes the transitive and strong classes and exchanges the source/sink classes; on the five-word strong fiber it fixes three words and exchanges the remaining two. There are two fixed unrooted classes, not one. This is the marked involution check to run before porting the spherical duality. Neither the (3,4,5) root nor the five known Fermat primes supplies a forcing step for Pollock's problems or the existence/nonexistence of a sixth Fermat prime.

## Replay

```js
const H=Array.from({length:16},()=>Array(16).fill(0)), c=[];
function go(K){
 if(c.length===15){let h=0,v=0;for(let i=0;i<15;i++){
   h+=+(c[i]!==c[(i+1)%15]);v+=+(c[i]!==c[(i+5)%15]);
 }H[h][v]++;return;}
 for(let i=0;i<3;i++)if(K[i]){K[i]--;c.push(i);go(K);c.pop();K[i]++;}
}
go([6,5,4]);
const F=[];
for(let h=0;h<16;h++)for(let v=0;v<16;v++)
 if(H[h][v]&&!F.some(([x,y])=>x<=h&&y<=v))F.push([h,v,H[h][v]]);
if(JSON.stringify(F)!=="[[3,14,30],[4,13,60],[5,10,90],[6,8,30],[7,6,60],[8,4,30],[9,2,30]]"||
   H.flat().reduce((a,b)=>a+b,0)!==630630)throw Error("frontier");
const B=[[3,2,0],[5,4,1],[7,3,1],[13,12,11],[19,18,15],[37,36,27],[73,9,3]];
const C=Array.from({length:36},(_,n)=>B.filter(([,d,a])=>n%d===a).map(([p])=>p));
if(C.filter(L=>L.length===1).length!==23||C.filter(L=>L.length===2).length!==13||
   JSON.stringify(B.map(([p])=>C.findIndex(L=>L.length===1&&L[0]===p)))!=="[0,5,7,11,15,27,3]")throw Error("cover");
function perm(k){return Array.from({length:15},(_,i)=>(i+k)%15);}
function step(x,k){return x^perm(k).reduce((y,j,i)=>y|(((x>>i)&1)<<j),0);}
for(const [k,p] of [[1,15],[5,3]]){
 let x=step(1,k), y=x, d=0;
 do{y=step(y,k);d++;}while(y!==x&&d<=16);
 if(d!==p)throw Error("period of the delta response");
}
```

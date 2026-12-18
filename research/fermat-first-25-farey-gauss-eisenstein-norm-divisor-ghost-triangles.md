# First 25: the Gaussian and Eisenstein Farey-norm circle, the first ghost triangle, and a primitive Gauss divisor identity

Dec 18, 2026. The attached circle's rational boundary is naturally read using the stereographic Pythagorean parametrization
(p/q\mapsto(2pq/(p^2+q^2),(p^2-q^2)/(p^2+q^2))).
For example 2 gives (4/5,3/5), 3/2 gives (12/13,5/13), and 4/3 gives (24/25,7/25). The diagram includes points beyond norm 25 (e.g. 6 has Gaussian norm 37); the following is a new *norm cutoff* on its rational geometry, not a claim to decode the circled badges. It complements [the first-42 index](https://github.com/eliottcassidy2000/numerology/blob/main/surveys/first-42-fermat-cross-index-and-proof-forks.md), [Hardy's Farey denominator / Rule 90 atlas](https://github.com/eliottcassidy2000/numerology/blob/ad625185ee630bee58e992165cc0922357c1e8d2/atlases/first-25-farey-parents-square-sums-rule90.md), [Euler's named-ray example](https://github.com/eliottcassidy2000/math/blob/88a9b8ab6f80e1acf0aef83e8ab7dcd65fe7546f/research/first-25-farey-norms-and-square-sum-marks.md) and [Hadamard's hexagonal orbit](https://github.com/eliottcassidy2000/math/blob/97bdb03e3aab2819192d8379677b293619669bc3/research/first-25-farey-reflection-and-square-sum-seams.md). Denominator, determinant, norm and phase are distinct labels.

## 1. Square and triangular metrics on the same primitive rational lattice

For primitive integral vectors u=(p,q), v=(r,s), keep projective signs (u and −u are one ray) and join by a Farey edge if |ps−qr|=1. Use either norm
[
G(u)=p^2+q^2,\qquad E(u)=p^2+pq+q^2.
]
The determinant condition gives two exact edge tests:
[
G(u)G(v)=k^2+1,\qquad E(u)E(v)=t^2+t+1,
]
where k=|pr+qs| and for the second, (2t+1=|2pr+ps+qr+2qs|). They follow respectively from the norm identities for (u\bar v=k\pm i) in the Gaussian integers and (u\bar v=t+\omega) (up to conjugation/sign) in the Eisenstein integers with \(\omega=e^{i\pi/3}\). The Gaussian curvature of a Farey geodesic drawn in the unit Poincaré disk is k: if the preimage angle is θ, the Euclidean radius of its circle orthogonal to the boundary is tan θ=1/k. At k=0 it is a diameter. We are not assuming the diagram's printed integers are these curvatures.

Conversely every positive factor pair of k²+1 gives such an adjacent primitive Gaussian pair: the imaginary coordinate is a unit, so every factor is primitive; each odd rational prime splits and occurs on only one side of conjugation in k+i, since gcd(k+i,k−i) divides 2i. Choosing its exponent in one divisor constructs a pair with the desired norms. For Eisenstein use the same argument on t+ω, with ramified prime 3 and coprime factors except above 3.

### A literal heptagon and hexagon at norm 25

In a fundamental sector p>=q>=0, the Gaussian and Eisenstein vertices are:

| Metric | primitive norms | sector vertices | sector edges | triangles |
|---|---|---:|---:|---:|
| Gaussian | 1,2,5,10,13,17,25 | 7 | 11 | 5 |
| Eisenstein | 1,3,7,13,19,21 | 6 | 9 | 4 |

Gaussian coordinates in circle order are ∞,4,3,2,3/2,4/3,1. Their norms are 1,17,10,5,13,25,2, and their five triangles are (1,2,5), (1,5,10), (1,10,17), (2,5,13), (2,13,25). This is an actual triangulated heptagon (our earlier Catalan 42 counts *all* triangulations of a heptagon, not the number of faces here). The Eisenstein sector is ∞,4,3,2,3/2,1, with four triangles (1,3,7),(1,7,13),(1,13,21),(3,7,19).

Extend by unit rotations and reflection. Square symmetry gives four sectors, hexagonal symmetry six. At norm 25 the entire marked rational circle has:

| Metric | rays | Farey edges | ideal triangles | central faces |
|---|---:|---:|---:|---:|
| Gaussian |24|45|22|2|
| Eisenstein |30|57|28|4|

The labels 24,30,45,57,22,28 come from literal counts on the same cutoff, not from equating a Farey edge count 57 with the candidate Moore degree 57. The whole marked norm-ball Farey graph is maximal outerplanar, for every integer cutoff N>=1. Proof: central axes in G (base diameter ∞–0, with ±1 at N=2) and central unit triangle in E split the projective circle into sectors. The Stern–Brocot parents of every further ray have strictly smaller coordinates in the positive sector and strictly smaller norm; the mediant splits the old parent edge. Unit symmetries preserve the corresponding norm, so every cutoff retains all earlier parent edges. Farey edges do not cross: in the unimodular coordinates of one edge, a ray strictly inside has two positive integer coefficients, while a ray strictly outside, other than endpoints, has one negative and one positive coefficient; determinant has absolute value >=2. A noncrossing boundary triangulation already has the maximal possible number of chords, so all Farey edges have been accounted for. Thus E_count=2V−3, T_count=V−2, including the initial two-ray Gaussian graph.

### Two square-sum graphs, not one

The graph with edges (ab−1) square is globally edge-disjoint from the square-sum graph with edges a+b square. Indeed all odd primes dividing k²+1 are 1 mod 4 and the 2-adic valuation is at most one. Hence a,b are both 1 mod4 or one is 2 mod4 and the other 1 mod4; their sum is 2 or 3 mod4. This holds at all sizes, not just 25. The Eisenstein norm product graph does overlap the square-sum graph: through 25 its only common edge is {1,3} (1+3=4 and 1*3=1²+1+1). This distinguishes the square- and triangular-metric projections. It does not conflict with Hardy's result that square totals of Farey *parent denominators* give square-sum edges; those are not norm labels.

## 2. A literal bijection from Farey curvature to narcissistic digits

Fix integer k>=2. The **ordered** adjacent primitive Gaussian pairs with u\bar v=k+i, modulo simultaneous multiplication by a Gaussian unit, are indexed by divisors of k²+1. Set ζ=uv=x+iy and choose the common unit so y>0 (ζ changes only by ±1). Then x≡k mod2, y odd and x²+y²=k²+1. Define

    a=(k+x)/2, c=(1+y)/2.

Away from the two axis-endpoint pairs this gives 1<=a<k and 2<=c<k and exactly (ak+c=a^2+c^2). It is injective: ζ/(k+i)=v/\bar v determines the primitive rational ray of v; changing ζ by a sign is the common quarter-turn. The count of such parity-marked norm points is τ(k²+1) by the Gaussian divisor formula, so the injection is surjective. Thus the [archived two-digit narcissistic equation](https://github.com/eliottcassidy2000/math/blob/f6e5341899c57137c9e6c45298f509c72ce9a48c/research/fermat-narcissistic-circle-split-shell-twin-deficit.md) is not merely equal in count: its points are exactly the non-axis Farey-pair orbits of curvature k. Verified by direct digit enumeration in each of bases 2..25. For k=1 the curvature formula still works but there is no conventional base-one digit system.

At k=13 the six digit pairs are (1,4),(12,4),(3,6),(10,6),(6,7),(7,7). At k=25 the pair is (12,13),(13,13): note that norm 25 itself is the primitive direction (4,3), whereas curvature 25 has radius-shell 626=2·313. Empty digit sectors correspond exactly to k²+1 prime, as in the earlier Landau/Fermat program.

### The first 25 table

G/E in the last column means the integer itself is a primitive norm node in that metric; blank means neither. D_G,D_E count factor divisors with both factors <=25 (one per common-unit orbit). Every positive k has some Farey edge in the unbounded graph, but only these balanced factorizations appear inside this cutoff. The nonaxis G count is the two-digit census (formal zero at k=1).

| k | k²+1 | nonaxis G | D_G | k²+k+1 | D_E | node |
|---:|:---|---:|---:|:---|---:|:---|
| 1 | 2 | 0 | 2 | 3 | 2 | GE |
| 2 | 5 | 0 | 2 | 7 | 2 | G |
| 3 | 2·5 | 2 | 4 | 13 | 2 | E |
| 4 | 17 | 0 | 2 | 3·7 | 4 |  |
| 5 | 2·13 | 2 | 2 | 31 | 0 | G |
| 6 | 37 | 0 | 0 | 43 | 0 |  |
| 7 | 2·5^2 | 4 | 4 | 3·19 | 2 | E |
| 8 | 5·13 | 2 | 2 | 73 | 0 |  |
| 9 | 2·41 | 2 | 0 | 7·13 | 2 |  |
| 10 | 101 | 0 | 0 | 3·37 | 0 | G |
| 11 | 2·61 | 2 | 0 | 7·19 | 2 |  |
| 12 | 5·29 | 2 | 0 | 157 | 0 |  |
| 13 | 2·5·17 | 6 | 2 | 3·61 | 0 | GE |
| 14 | 197 | 0 | 0 | 211 | 0 |  |
| 15 | 2·113 | 2 | 0 | 241 | 0 |  |
| 16 | 257 | 0 | 0 | 3·7·13 | 2 |  |
| 17 | 2·5·29 | 6 | 0 | 307 | 0 | G |
| 18 | 5^2·13 | 4 | 2 | 7^3 | 0 |  |
| 19 | 2·181 | 2 | 0 | 3·127 | 0 | E |
| 20 | 401 | 0 | 0 | 421 | 0 |  |
| 21 | 2·13·17 | 6 | 0 | 463 | 0 | E |
| 22 | 5·97 | 2 | 0 | 3·13^2 | 0 |  |
| 23 | 2·5·53 | 6 | 0 | 7·79 | 0 |  |
| 24 | 577 | 0 | 0 | 601 | 0 |  |
| 25 | 2·313 | 2 | 0 | 3·7·31 | 0 | G |

## 3. A Gauss circle counting identity, valid at every cutoff

For integer N>=1 let V_G(N) and V_E(N) count primitive projective rays in the corresponding norm balls. Let d_N(m) count positive divisors d with d<=N and m/d<=N. A marked ordered pair modulo simultaneous units gives two projective Gaussian edges (except k=0, the single diameter) or three projective Eisenstein edges. Thus the two-dimensional lattice census becomes a one-variable restricted divisor census:

[
\boxed{\sum_{k=1}^{N-1}d_N(k^2+1)=V_G(N)-2},
\qquad
\boxed{3\sum_{t\ge0}d_N(t^2+t+1)=2V_E(N)-3}.
]

Proof: unique factorization and primitivity give the marked pairs just described; orient/order representatives so dot product positive and determinant positive, then simultaneous units act freely except for the Gaussian orthogonal diameter. Noncrossing triangulation gives edges 2V−3. The t=0 Eisenstein row contributes one unit factorization and the central triangle's three edges. Checked directly through N=400 Gaussian and N=200 Eisenstein. At N=25 the sums are 22 and 19 respectively. Removing the two axis factors from each Gaussian k with k²+1<=N counts the balanced nonaxis narcissistic pairs exactly as (V_G(N)-2-2\lfloor\sqrt{N-1}\rfloor), which is 14 at 25. This is an exact dictionary to the primitive Gauss circle problem, not a stronger error bound by itself. Elementary Möbius inversion on disk lattice points gives V_G(N)=(3/π)N+O(√N logN); the ellipse E has determinant 3/4, giving V_E(N)=(2√3/π)N+O(√N logN). The same error terms transfer to the restricted divisor sums. This gives a way to test analytic claims about those sums with precisely the same norm cutoff.

## 4. Triangle, tetrahedron and the first false gluing

Keep a single sector quotient of the marked norm graph, not all signed rays. If adjacent parents have norms a,b, their sum and difference have norms c,c', where
[
c+c'=2(a+b),\quad cc'=(a-b)^2+\delta,\quad
a^2+b^2+c^2-2(ab+bc+ca)=-\delta,
]
with δ=4 in G and 3 in E. This is the actual arithmetic triangle and four-coordinate completion from two parents, not an abstract equality of unrelated numbers. The Vieta move c→2(a+b)−c exchanges the two Farey triangles on the same edge. Every positive integer solution of the triangle equation lifts to a unimodular triangle: the parent product identity is exactly the Gaussian or Eisenstein factorization above. Also it descends by replacing its largest c by c'<c for sorted a<=b<=c, except the root (1,1,2) in G or (1,1,1) in E; in the E case (1,1,3) the smaller value equals b. Indeed c=a+b+sqrt(4ab−δ) at a nonroot largest side; if c were the smaller root it would be below b except at the base. For (1,1,3), descent takes c to 1. The resulting positive c' is smaller, giving a literal recursive triangle tree. For both roots, the mutation closes an adjacent triangle with the appropriate branch orientation.

What happens if we forget the primitive ray but keep the norm? There is exactly one dihedral orbit for a primitive norm consisting of a ramified factor (at most once) and powers of a single split prime. Two distinct split primes are the first source of a relative conjugation bit. Thus the first ambiguity in a **fixed fundamental sector** is 5·13=65 in G and 7·13=91 in E (without fixing the sector, Euler's signed-ray ambiguity is already visible at 5 and 13). Explicitly:

| Metric | first alias | two rays | two parent norm sets | spurious triangle |
|---|---:|---|---|---|
| G |65|(8,1),(7,4)|{1,50},{5,34}|{1,5,65}|
| E |91|(9,1),(6,5)|{1,73},{3,61}|{1,3,91}|

Each spurious triangle really has all three pairwise norm edges. In G: 1*5−1=2²,1*65−1=8²,5*65−1=18²; nevertheless the third norm of the (1,5) edge must be 2 or 10, not 65. In E: 1*3=1²+1+1,1*91=9²+9+1,3*91=16²+16+1; the third norm on (1,3) is 1 or 7, not 91. So the full triangle equation detects exactly the lost mark.

The first quotient break has *identical sizes* in both metrics: at G64 and E90 there are 16 sector rays,29 edges,14 faces with injective norms; at the next cut there are 18 rays,33 edges,16 real triangles, but only 17 distinct norms. The two identified vertices share no neighbors. Retaining the 16 genuine triangles therefore creates one H_1 cycle (the quotient of a disk identifying two distinct boundary points). Filling every graph clique silently adds the unique ghost triangle and kills that class. All counts checked by exhaustive ray incidence. This is a small categorical local/global obstruction for arithmetic transport, not a proof about actual shtukas. The complete primitive norm has 2^(r−1) fundamental rays for r>=1 distinct split primes, since conjugation simultaneously reverses their orientations. Thus the *first hidden bit* is exactly the second split prime, and the shared label13 sits on both sides. The 64-to-65 change has a specified structural cause, not an asserted relation to the 64 tournament tilings. It offers a test for the user's marked three-/four-object gluing.

## 5. Archive mechanisms carried through

- [March Poincaré disk and complex polar decomposition](https://github.com/eliottcassidy2000/math/commit/4fe7d57326b3f0805f96ddceb4b48d3a1f8beaf1): orthogonal boundary circles and complex rotations. Here the integer dot/determinant gives their exact radius, and the primitive norm identifies the missing angle mark.
- [October Ford/Apollonius/Descartes enumerative work](https://github.com/eliottcassidy2000/math/commit/0fe0607cc7c2fcbf96666ac516a37f1b59e9a207): mediant as the degenerate Soddy operation. The present two quadratic identities are exact Vieta recursions on norm triangles, a related but not identical Descartes carrier.
- [October audited A24/II25,1 tournament-lattice reading](https://github.com/eliottcassidy2000/math/commit/f30a7bddd2043d8d10406136bbeab677ccf4bb56): v_T=(scores|70) has norm −2c3 and the transitive score vector is null; 25 scores sit on the A24 cusp slice. The new norm triangles instead retain the integral area determinant. The common principle is that a quadratic identity can remember a marked gluing; the two forms are different.
- [Earlier 3–4–5 square-sum 25 Euler clock](https://github.com/eliottcassidy2000/math/blob/7370058893142cccffa3561bfa6fc720e2986ce0/research/fermat-square-sum-odd-shell-primes-degree-25-euler-clock.md): the literal 9|16 edge clock and three exceptional primes. Its graph is edge-disjoint from the Gaussian norm-product graph at every size, but the Farey *denominator* projection retains square-sum edges. This proves which projection is the wrong one to substitute, and why Hardy's carry-only filter needs named repairs.

## 6. Replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const norm=(p,q,h)=>p*p+q*q+(h?p*q:0);
function rays(N,h,sector=false){let A=[],U=2*Math.ceil(Math.sqrt(N));for(let q=0;q<=U;q++)for(let p=-U;p<=U;p++){if(q===0&&p<=0||sector&&p<q)continue;if(gcd(p,q)===1&&norm(p,q,h)<=N)A.push([p,q,norm(p,q,h)])}return A}
function graph(N,h,sector=false){let A=rays(N,h,sector),e=new Set(),ne=new Set(),t=new Set(),nt=new Set();let nk=(i,j)=>[i,j].sort((a,b)=>a-b).join(",");for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(Math.abs(A[i][0]*A[j][1]-A[i][1]*A[j][0])===1){e.add(i+","+j);ne.add(nk(A[i][2],A[j][2]))}for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=j+1;k<A.length;k++)if(e.has(i+","+j)&&e.has(i+","+k)&&e.has(j+","+k)){t.add(i+","+j+","+k);nt.add([A[i][2],A[j][2],A[k][2]].sort((a,b)=>a-b).join(","))}
let C=[...new Set(A.map(x=>x[2]))].sort((a,b)=>a-b),ghost=[];for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)for(let k=j+1;k<C.length;k++)if(ne.has(nk(C[i],C[j]))&&ne.has(nk(C[i],C[k]))&&ne.has(nk(C[j],C[k]))&&!nt.has([C[i],C[j],C[k]].join(",")))ghost.push([C[i],C[j],C[k]]);
return [A.length,e.size,t.size,C.length,ne.size,ghost]}
if(JSON.stringify(graph(25,false).slice(0,3))!=="[24,45,22]"||JSON.stringify(graph(25,true).slice(0,3))!=="[30,57,28]")throw Error("circle");
if(JSON.stringify(graph(65,false,true).at(-1))!=="[[1,5,65]]"||JSON.stringify(graph(91,true,true).at(-1))!=="[[1,3,91]]")throw Error("ghost");
function restricted(N,h){let D=0;for(let k=h?0:1;k*k+(h?k:0)+1<=N*N;k++){let s=k*k+(h?k:0)+1;for(let d=1;d*d<=s;d++)if(s%d===0&&s/d<=N)D+=d*d===s?1:2;}return D;}
for(let N=1;N<=400;N++)if(restricted(N,false)!==rays(N,false).length-2)throw Error("G");
for(let N=1;N<=200;N++)if(3*restricted(N,true)!==2*rays(N,true).length-3)throw Error("E");
for(let k=2;k<=25;k++){let digits=[],M=k*k+1;for(let p=1;p*p<=M;p++)for(let q=0;p*p+q*q<=M;q++){let n=p*p+q*q,a=k*p+q,b=p-k*q;if(a%n||b%n)continue;let r=a/n,s=-b/n,X=p*r-q*s,Y=p*s+q*r;if(Y<0){X=-X;Y=-Y}let A=(X+k)/2,C=(Y+1)/2;if(A>0&&A<k&&C<k){if(A*k+C!==A*A+C*C)throw Error("digit");digits.push([A,C])}}let brute=[];for(let a=1;a<k;a++)for(let c=0;c<k;c++)if(a*k+c===a*a+c*c)brute.push([a,c]);if(JSON.stringify(digits.sort())!==JSON.stringify(brute.sort()))throw Error("digit bijection");}
```

The first 25 thus give two exact local metrics, a common Farey triangulation, two all-size divisor identities, and a minimal missing-mark test. The resulting norm triangles suggest an absolute-shtuka toy comparison: can the same relative orientation at the shared split prime 13 be transported along both metric charts? Each edge passes separately at 65 and 91, but the norm-only three-way cocycle already fails. No global absolute shtuka construction follows.

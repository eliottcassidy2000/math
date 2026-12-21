# The 27-to-125 transition: trace-unit shell, Petersen geometry, and tetrahedral prime lifts

This connects the early [K(n,2) commuting-graph cube counts 27 and 125](https://github.com/eliottcassidy2000/math/commit/48cbda1f1e0bd2924a84e1460bf61d6f47ca8fa8), the [induced planar 27-clock from a 3–4–5 Eisenstein hexagon](https://github.com/eliottcassidy2000/math/commit/183f919c989840cb53ac38bb4eff5d7375ab1408), the [125 rigid tournament address board and paired Moore obstruction](https://github.com/eliottcassidy2000/math/commit/4ea517229c859ae3a513f0f5d25b4a82256d403b), and [Euler's marked trace and Pollock lift](https://github.com/eliottcassidy2000/math/blob/7b5002a939f67b658e0941fab04ce3297d58efe6/research/euler-27-125-marked-trace-and-pollock-lift.md). We give a new exact geometric family in which the distinguished *same trace unit* changes shell from the planar ternary register to the Petersen nonsquare register. It is not an identification of the original C27 with a field tournament, nor a construction of a degree-57 Moore graph.

## 1. A literal cube of three opposite-edge registers

In the Kneser graph K(n,2), a vertex is an edge of K_n; adjacency means disjoint edges. Give each selected edge either orientation, and require the selected support to be independent in the Kneser graph. For n=3 there are three independent choices (absent, forward, reverse) on the triangle edges, giving 3³=27 address states. For n=4 the six K4 edges are grouped into the three disjoint opposite-edge pairs, the perfect matchings of the earlier Fibonacci-box construction. Each pair has five allowed states: absent, either direction on one edge, either direction on its opposite. Hence 5³=125 address states. Label these paired states by 0, ±1, ±2 in F5; square value distinguishes the two legs while sign distinguishes directions. Label the triangle states by 0, ±1 in F3. The field labels are a chosen encoding; the orientation rules alone do not impose addition.

Now use the two fields F_(p³), p=3,5. The nondegenerate symmetric trace pairing B(x,y)=Tr(xy) defines Q(x)=Tr(x²) on the three-dimensional F_p space, with projective point graph adjacency B(x,y)=0 between distinct lines. This pairs the line labelled d with d^-1 ker Tr; it is the ordinary symmetric polarity on the same point/plane dictionary, after inversion of one chart relative to Euler's marked d ker Tr rule.

The trace form has square Gram determinant: in any F_p basis the embedding matrix M has rows indexed by the three Frobenius powers, and the Gram is M^T M. Frobenius cyclically permutes its three rows, an even permutation, so det M belongs to F_p and is nonzero. Thus the trace Gram is isometric over F_p to the standard three-dimensional dot product (the standard classification of nondegenerate quadratic forms over odd finite fields). The trace mark 1 itself has Q(1)=3. Therefore it is a nonzero isotropic point at p=3, and a nonsquare-norm direction at p=5.

## 2. The three geometric shells, with exact Moore cutoff

Write χ for the F_p quadratic character and e=χ(−1). In this three-dimensional form of square determinant:
- there are p+1 isotropic projective lines;
- there are p(p+e)/2 square-norm lines;
- there are p(p−e)/2 nonsquare-norm lines.

For example the vector counts of a fixed nonzero norm t are p²+χ(−t)p, with p² vectors of norm zero (including zero); divide each projective nonzero category by p−1. These formulas can also be derived from the two-dimensional norm counts used below. On the plane perpendicular to a line, the determinant class is the class of that line's norm. A binary form with sign χ(−det)=κ has p−κ solutions to any nonzero norm under a nondegenerate form (split product if κ=1, nonsplit field norm if κ=−1). Counting half the possible nonzero norm values and dividing by p−1 yields degree

    square shell: (p−e)/2,
    nonsquare shell: (p+e)/2.

The isotropic shell has no internal edges (two orthogonal isotropic lines in an odd-dimensional nondegenerate form would span a forbidden totally isotropic plane).

Any two distinct projective lines have at most one common perpendicular line, so the induced graphs have no four-cycles. Three pairwise orthogonal nonsquare lines would give a Gram determinant of nonsquare class, contradicting the ambient square class. The nonsquare graph therefore has girth at least five. Its Moore excess over the diameter-two bound d²+1 is

    p=1 mod4: |V|−(d²+1) = (p−5)(p+1)/4;
    p=3 mod4: |V|−(d²+1) = (p−1)(p+5)/4.

In particular p=5 is the **only** prime giving equality in this orthogonality family. At p=5 the nonsquare graph is cubic on ten vertices, triangle- and square-free; every radius-two ball has exactly ten vertices, so this is the Petersen graph.

The square shell has degree two exactly at p=3 and p=5. An orthogonal pair of square lines has a third perpendicular square line (ambient determinant square), so those shells are disjoint triangles: one triangle on three vertices at p=3, **five triangles on fifteen vertices at p=5**.

Explicit shell atlas:
- F3³: 27 vector addresses; projective 4 isotropic, 3 square (triangle), 6 nonsquare (three disjoint matched pairs).
- F5³: 125 vector addresses; projective 6 isotropic, 15 square (five disjoint orthogonal triples), 10 nonsquare (Petersen).

The unit trace address lands in the isotropic four-point shell in the first case and the actual Petersen shell in the second. This is the precise 3³-to-5³ transition in one common comparison geometry.

At p=5 the ten nonsquare directions can be named by 2-subsets of the five square orthogonal frames: each such direction misses exactly two frames (none of their lines is perpendicular to it). The missing-frame pair determines the direction, and two directions are orthogonal iff the missing-frame pairs are disjoint. These exact finite statements were checked on the 31 projective directions. A concise replay is below.

This also fits the projective rotational groups: Ω(3,3)≅PSL2(3)≅A4 and Ω(3,5)≅PSL2(5)≅A5, while SO(3,3) and SO(3,5) are the corresponding PGL2 groups of order24 and120. Their shell decompositions distinguish the tetrahedral and icosahedral rotation structures. This uses the standard finite orthogonal-group identification; the shell graph proof itself requires no classification of finite simple groups.

## 3. The same trace class detects the Pollock derivative gate

Let T(n)=(n³−n)/6, the shifted tetrahedral number. At p=3, fixing n=c+3j makes j -> T(c+3j) a bijection Z_3→Z_3: its derivative is (3n²−1)/2, a unit, and modulo3 it is affine with nonzero slope. Thus output mod27 requires n mod81 together with the fixed first ternary digit, exactly Euler's result. This is the characteristic in which Tr(1)=0.

For every odd p>3, the derivative T'(n)=(3n²−1)/6 fails to vanish mod p exactly when 3 is a nonsquare. Thus the trace unit is in the nonsquare shell exactly when the tetrahedral polynomial has **no critical point** on F_p. This is a literal common quadratic character, not a comparison of two unrelated counts.

If χ(3)=−1, fibers of T over F_p have size 0,1 or3 (no repeats; two roots imply a third). The off-diagonal fiber pairs solve x²+xy+y²=1, because T(x)=T(y) factors by x−y. The conic has p−χ(−3) ordered pairs, and none is diagonal when χ(3)=−1. Each size-three fiber contributes six such pairs, so the number of image residues is

    p − 2(p−χ(−3))/6 = (2p+χ(−3))/3.

Every attained residue has all of its p-adic lifts with the same number of preimages, by the nonzero derivative. Since the image mod p has size >p/2, its sum with itself covers all residues by the elementary translate-intersection argument. Choosing a first-residue representation and lifting one summand establishes **two shifted tetrahedral summands cover every residue mod p^k for every k**.

For p=5 the single-summand image has 3/5 of the residues, giving exactly 75 mod125, and two suffice. Every Fermat prime F_n with n>=1 is 5 mod12, hence χ(3)=−1 and e=1. So this exact local two-summand result holds at *all* putative Fermat-prime rungs >=5, whereas only the first such prime, 5, gives a Moore graph in the above orthogonality family. The local Pollock result does not imply positive integral representation or an exclusion of further Fermat primes; it identifies the shared regular residue mechanism and its limits.

## 4. Why raising the fivefold precision requires more than the residue Petersen

For p-adic precision k>=2, take primitive projective lines in (Z/p^k)^3 whose norm is a unit of fixed square class. Each residue line lifts to exactly p^(2(k−1)) projective lines. For a fixed lifted line, each orthogonal residue neighbor lifts to p^(k−1) orthogonal neighbors, because one regular linear equation removes one of the two projective coordinate digits. Thus the residue degree-three Petersen shell becomes a degree-3·5^(k−1) cover with 10·5^(2(k−1)) vertices over Z/5^k, but not a girth-five Moore graph.

Indeed take one unit line x and a distinct same-residue line y=x+p^s z with z primitive in x^⊥, 1<=s<k (after adjusting the coefficient along x). A common perpendicular line w must satisfy w⊥x and z·w=0 mod p^(k−s). In the rank-two perpendicular plane the latter is a primitive linear equation. The resulting projective direction mod p^(k−s) has exactly p^s lifts to precision k, all with the same norm class. If the direction is a residue neighbor in the chosen shell, these are p^s common neighbors. In the nonsquare Petersen shell choose z perpendicular to any one of x's neighbors inside x^⊥. Then already k=2 has at least p common neighbors of x,y, hence four-cycles. The extra integral phase must be pruned or changed; a homogeneous lifted square cannot preserve Moore's unique-neighbor rule.

This separation is directly analogous to the archived fixed Pollock rail's singular mod125 gate: residue-level comparison and the next integral digit are distinct. Here the new proof says exactly which wedge valuation controls duplicated perpendicular contacts.

## Finite replay at 5

```js
let V=[];
for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++){
 let x=[a,b,c],i=x.findIndex(y=>y!==0);if(i>=0&&x[i]===1)V.push(x);
}
const dot=(x,y)=>x.reduce((s,v,i)=>s+v*y[i],0)%5;
let S=V.filter(x=>[1,4].includes(dot(x,x))),T=V.filter(x=>[2,3].includes(dot(x,x)));
let groups=[];
for(let x of S)if(!groups.some(g=>g.includes(x)))groups.push([x,...S.filter(y=>y!==x&&dot(x,y)===0)]);
let pairs=T.map(t=>groups.flatMap((g,i)=>g.every(s=>dot(s,t)!==0)?[i]:[]));
if(groups.length!==5||groups.some(g=>g.length!==3)||pairs.some(x=>x.length!==2)||new Set(pairs.map(x=>x.join())).size!==10)throw Error("labels");
for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)if((dot(T[i],T[j])===0)!==pairs[i].every(x=>!pairs[j].includes(x)))throw Error("Petersen");
```

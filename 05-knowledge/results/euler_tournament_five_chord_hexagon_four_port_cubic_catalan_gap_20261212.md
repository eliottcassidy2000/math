# A five-vertex hexagon, a four-vertex cubic, and an exact Catalan-type gap

## The other six-bit dictionary: a triangle in the actual chord graph

Fix the marked spine 1→2→3→4→5. Its free chord graph is a theta graph with endpoint pair 1,5: the three route lengths are 1 (15), 2 (13,35), 3 (14,24,25). This gives a marked triangle D={13,35,15} and a complementary path S={14,24,25}. Unlike the [star in the contracted tetrahedron](https://github.com/eliottcassidy2000/math/blob/c684d4f4ed7a9e34550065b4325b1b77cc08ce20/05-knowledge/results/shannon_six_bits_tournament_seam_catalan_discriminant_20261212.md), these are actual arcs of the five-vertex tournament.

Give the triangle the reference orientation 1→3→5→1, and orient the path chords increasingly as reference. Use the three doubled seam-word bits on D and the three singleton bits on S. By the [exact sampler classification](https://github.com/eliottcassidy2000/math/blob/1da7e433e4f601bd534d082e75415b18b5038305/05-knowledge/results/shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md), the six possible sampling-gap masks are *exactly* the six **transitive orientations of the physical chord triangle in its all-light S fiber**. The two cyclic endpoints are the all-light and all-heavy D states. Deleting them from their three-cube leaves a hexagon whose alternating vertices first separate at ratio 4 or 2+√3. The gap is a gap of sampling, not the physical seam minimum.

This does not descend even to unmerged tournament isomorphism for **any** choice of the fixed S word, not only the displayed orientation. In each of the eight chord-triangle fibers, a transitive orientation is isomorphic to a tiling outside its six-state locus. The attached replay finds the witness in each case. For S=000 and bit order 13,35,15,14,24,25, masks 1 and 7 are already isomorphic, via the order (2,3,1,4,5) on the former. They are respectively transitive and cyclic **on the marked chord triangle**. Under the actual symmetry of the marked spine (reversal with all arrows reversed), the action on D and S is a simultaneous transposition in each triple. The unmarked isomorphism relation is different from this marked action and from the two independent S3 label permutations of the scalar threshold mask.

## A weighted four-vertex tournament that physically returns the cubic

For positive A,B, use the six arcs
```
1→2 : 1       2→3 : B/2    3→1 : 1
2→4 : 1       4→1 : A      4→3 : B/2.
```
The labels are weights, not multiplicities. Hold the linear return cost of the marked apex 4 at 1 and put x on the other three diagonal positions of xI minus adjacency (at 4 the diagonal is 1 instead of x). Eliminating the apex by Schur complement adds precisely the two physical routes 2→4→1 and 2→4→3. The remaining response matrix is
```
        [0 1 0]
    M = [A 0 B],       det(xI−M)=x³−Ax−B.
        [1 0 0]
```
The two nonconstant coefficients are the weighted two-cycle and three-cycle after elimination. The determinant is a **marked return polynomial**, not a claim about the ordinary adjacency characteristic polynomial of the unweighted four-vertex tournament. When A,B are positive integers and B≥2, replace the last edge weight by 1 and the direct 2→3 weight by B−1; the same response now has all integer weights.

The discriminant in this sign convention is Δ=4A³−27B². For the usual depressed cubic x³+ax+b it is −(4a³+27b²): the squared constant term is essential, unless b denotes its square. With A=3r², the two turning-point heights are −B±2r³; their product times −27 gives Δ. Thus the 4 and 27 are forced by the cubic return, not chosen graph orders. On the fixed B=1 rail, consecutive A=1,2,3 give:
- Δ=−23, plastic cubic x³−x−1;
- Δ=5, the golden factorization (x+1)(x²−x−1);
- Δ=81, the positive-discriminant cubic x³−3x−1.

There is also a precise 3→9→27 vertex tower for the factor 27. Lexicographically replace every port of a three-vertex cyclic tournament by another directed triangle. On vectors constant inside each block its adjacency contracts to 3P+I, where P is the three-cycle permutation. The centered three-port determinant is multiplied by 3³=27. On 27 vertices, compressing both ternary levels gives 9P+4I, so the second level pays another factor 27. This is a physical three-channel scaling law, distinct from simply assigning the numeral 27 to a tournament isomorphism class.

## Two different square–cube cuts

At A=3u and B=2v, Δ=108(u³−v²). Mihăilescu's [Catalan theorem](https://doi.org/10.1515/crll.2004.048) gives the unique nontrivial consecutive-power point u=2,v=3, hence A=B=6 and Δ=−108. The positive integer-weight circuit above realizes it without splitting the cubic into scalar lines.

A second cut gives a different sharp result: when A=s² and B=t³ with positive integers s,t,
```
              |4 s⁶−27 t⁶| ≥ 23.
```
Equality is attained at (s,t)=(1,1), so the plastic cubic is a closest-to-zero discriminant on this integer slice. Here the square and cube values are (2s³)² and (3t²)³; their roles are interchanged relative to the raw coefficient exponents. To prove the sharp gap, sieve 4s⁶−27t⁶ in [−22,22] modulo 7,27,64. The only survivors are 0 and 4. Zero is impossible for positive s,t by the 3-adic exponents, which would be 0 and 3 modulo 6. The +4 residue forces t even and reduces to the classical equation
```
    (s²)³ − 2·(3t²/2)³ = 1.
```
Its only integral solutions are (1,0) and (−1,−1), by the [classical cubic result in Hayashi](https://www.jstage.jst.go.jp/article/tmj1911/20/0/20_0_252/_pdf/-char/en#page=3). Neither has both coordinates positive. This is a discrimination theorem on a specific square/cube family, not a new proof of Catalan or a minimum over all cubic polynomials.

One further local surprise: the primes for which reducing the **exceptional +4 equation** modulo p forces t≡0 are **exactly {2,7,13,19,61}**. Their product is 122·1729. The replay checks primes through 421. For p>421, the smooth projective plane sextic 4S⁶−27T⁶=4Z⁶ has genus 10, so [Weil's finite-field bound](https://download.uni-mainz.de/mathematik/Algebraische%20Geometrie/Lehre/WS23.Padische.Weil.nf.pdf) gives more than 12 points. At most six lie on T=0 and six at infinity; a surviving affine point with T≠0 exists. Nonetheless the equation has **positive nonzero real coordinates and nonzero coordinates locally at every p**. For any prime choose t a sufficiently high nonzero p-power and apply Hensel at s=1 to 4s⁶−27t⁶−4, whose derivative there is 24. The Thue proof removes a global positive integral point that no one local test above can remove. Here 19 and 61 are genuinely forced residue primes, not just similar-looking values.

## Replay: the chord-fiber obstruction and both residue checks

```js
const D=[[0,2],[2,4],[4,0]],S=[[0,3],[1,3],[1,4]],P=[[0,1],[1,2],[2,3],[3,4]];
const perms=a=>a.length===0?[[]]:a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(t=>[x,...t]));
const Q=perms([0,1,2,3,4]);
function E(m){const e=Array.from({length:5},()=>Array(5).fill(0));P.concat(D,S).forEach(([a,b],i)=>{if(i>=4&&m>>(i-4)&1)[a,b]=[b,a];e[a][b]=1;});return e;}
function key(e,p){let w=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)w=2*w+e[p[i]][p[j]];return w;}
const A=Array.from({length:64},(_,m)=>Math.min(...Q.map(p=>key(E(m),p))));
if(new Set(A).size!==12||A[1]!==A[7])throw Error("orbit");
for(let s=0;s<8;s++){
 if(!A.slice(8*s+1,8*s+7).some(c=>A.some((v,k)=>c===v&&(k>>3!==s||k%8===0||k%8===7))))throw Error("bad slice");
}
const mod=(x,m)=>(x%m+m)%m;
const powers=m=>[...new Set(Array.from({length:m},(_,x)=>Number(BigInt(x)**6n%BigInt(m))))];
const sig=m=>{let A=powers(m);return new Set(A.flatMap(x=>A.map(y=>mod(4*x-27*y,m))));};
const vals=Array.from({length:45},(_,i)=>i-22).filter(x=>[7,27,64].every(m=>sig(m).has(mod(x,m))));
const prime=n=>n>=2&&!Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).some(d=>n%d===0);
const bank=Array.from({length:422},(_,i)=>i).filter(prime).filter(p=>{
 const A=powers(p);return !A.some(v=>v&&A.some(u=>mod(4*u-27*v-4,p)===0));
});
if(vals.join()!=="0,4"||bank.join()!=="2,7,13,19,61")throw Error([vals,bank]);

```

## The six infinity directions carry exactly S3 × C2

The exceptional +4 sextic has, at infinity, the six roots of 4z⁶=27. They are ±√3/c_j, where c_j ranges over the three roots of c³=2. Conversely each z recovers its marked c_j=2z²/3 and its marked square root 2z³/3 of 3. Thus the splitting field is the compositum of the S3 splitting field of c³=2 with Q(√3). The former's only quadratic subfield is Q(√−3), from discriminant −108. Accordingly its Galois group is literally S3×C2, and the action on infinity is the product of the three cube choices and the two signs.

At primes p≥5 the number N_p of rational infinity directions is 0, 2, or 6. It is nonzero exactly when both √3 and a cube root of 2 exist modulo p. For p≡11 mod 12 there are two; for p≡1 mod 12 with 2 a cube there are six. The other primes have zero. For example 11 has two directions, 109 has six, and all four odd residue-bank primes 7,13,19,61 have none (at 13 and 61 the cubic test fails). At those four forcing primes all six projective F_p points are instead on the finite t=0 axis. Every t divisible by p has six distinct Hensel lifts of s, so at modulus p^n the exact count is 6 p^(n−1). No t not divisible by p can lift. This is a six-sheet local transport law despite the absence of any global positive integral lift.

By [Chebotarev](https://www.numdam.org/articles/10.1007/BF02698692/), the infinity counts 0, 2, 6 have prime densities 2/3, 1/4, 1/12. The first three prime-averaged moments are consequently **1, 4, 20**. The 20 is the count of ordered triple-orbits of the six directions: five equality partitions of the three cubic labels and four relative sign patterns. The simultaneous relabeling of the three seam-word pairs *also* gives 20, but by a different quotient (multisets of three from four two-bit states). The common count is exact; it does not identify the two orbit structures or supply the missing triangle orientation after the spine is forgotten.

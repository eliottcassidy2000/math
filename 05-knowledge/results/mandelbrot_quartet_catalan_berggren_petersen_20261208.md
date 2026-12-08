# A marked quadratic quartet, a Catalan collision, and the Petersen lift

## Four integer parameters, with the critical point marked

For f_c(z)=z²+c, the real Mandelbrot slice is [-2,1/4]. For c in that interval, beta=(1+sqrt(1−4c))/2 is a real fixed point, c≥−beta, and [-beta,beta] is forward invariant. For c<−2, c²+c>beta and the orbit subsequently escapes above beta. For c>1/4, f_c(x)−x=(x−1/2)²+c−1/4>0 and the real critical orbit cannot have a finite limit. Thus its integer points are exactly −2,−1,0. The fourth marked vertex +1 is the first escaping integral parameter. Critical orbits: −2: 0→−2→2→2; −1: 0↔−1; 0: 0↺; 1: 0→1→2→5→26→…. The mark is essential: starting at 26 instead of 0 for c=1 is not a new parameter. The four vertices are a discrete classification, not an assertion of four Mandelbrot components.

The formal period-two factor is x²+x+c+1. Its roots map by x→−1−x, and their negatives are the fixed points of f_(c+1). This is a conjugacy between the *sets of roots*, not of the return maps: the swap on the first set is forgotten on the fixed-point side. The period-two discriminants across the quartet are 5,1,−3,−7; the fixed-point discriminants are 9,5,1,−3. In particular f_−2 swaps (1/φ,−φ), and f_−1 fixes their negatives (−1/φ,φ). The same golden roots thus sit in two genuinely different arrangements. At c=−3/4 the formal two-cycle degenerates to one fixed point; this parameter is not among the four.

Integer-state strengthening: for N≥3 set b=floor((1+sqrt(1+4N))/2). The initial integers with bounded orbit under x²−N are exactly ±b and ±(b−1) if N=b²−b or b²−b+1, and none otherwise. A bounded orbit must stay within |x|≤beta, and every iterate must have x²≥N−beta. Only magnitudes b−1,b can qualify. For b≥3, N−beta≥b²−2b>(b−2)²; for b=2, N≥3 gives N−beta>0. If b−1 qualifies then N≤(b−1)²+beta, hence N≤b²−b+1. Otherwise ±b cannot map into themselves, because N lies in [b²−b,b²+b). In the two exceptional cases the surviving magnitudes close: at N=b²−b the two fixed points are b and −(b−1); at N=b²−b+1 the 2-cycle is (−b,b−1), with both surviving magnitudes feeding it. N=0,1,2 directly yield initial bounded integer sets respectively [−1,1], [−1,1], [−2,2]. In particular −8,−9,−27 are not integer-orbit exceptions.

## A literal 9-to-8 Fermat-prime projection of the ternary tree

Use (m,n) for (m²−n²,2mn,m²+n²), root (2,1), and the Berggren branches A:(2m−n,m), B:(2m+n,m), C:(m+2n,n). The two projective rails are [m:n] mod 3 and mod 5, with ∞ when n=0. There are 1,3,8,18,24 different joint projective readings at exact depths 0,1,2,3,4 respectively. The nine depth-two words have exactly one collision: CB=(9,4) and CC=(6,1), read as (0,1) in the two rails. They agree as signed vectors mod 3, and are negatives as vectors mod 5. The triangles are (65,72,97) and (35,12,37). Restoring the signed vectors mod 15 separates **all 9** depth-two words and **all 27** depth-three words; at depth four that truncation first fails (75 addresses for 81 words). This makes Catalan’s numbers count an actual signed-to-projective quotient: nine words, eight readings, one identification. Mihăilescu shows that among perfect powers the unit budget 3²−2³=1 is exceptional; the theorem does not cause the projective collision, whose cause is the lost sign mod 5.

The Möbius maps are 2−1/t, 2+1/t and t+2. In odd prime characteristic they generate all translations by iterating t+2, and the two signed inversions. The translations with −1/t generate PSL₂; the extra inversion contributes determinant class −1. Thus the image at 3 is PGL₂(F₃)≅S₄ on four directions, and at 5 is PSL₂(F₅)≅A₅ on six projective labels (the abstract A₅ also has its five-label action). The underlying linear action at 3 is GL₂(F₃): the determinant-one generators plus a determinant −1 matrix generate it. An order-two double transposition of the four directions lifts via J:(u,v)↦(−v,u), whose square is −I. The eight nonzero vectors in F₃² form four antipodal pairs, like the eight cube vertices, but these two actions cannot be identified equivariantly over the four pairs: the cube has order-two lifts of a double transposition, whereas both ±J have order four. Keep the common reference and signs, not just the 8 versus 9.

## Odd cycles, Fermat clocks, and the five-vertex tournament

At c=−2 the angle fold is exact: f_−2(2cos(2πt))=2cos(4πt), so period at reduced t=a/N for odd N is the least k>0 with 2^k=±1 mod N. For every m≥3, denominator 2^m−1 yields period m, by size of 2^k±1 for k<m. This realizes every odd cycle of length ≥3 dynamically. A directed cycle is not itself a Moore graph; forgetting orientation on an odd m-cycle gives the degree-two Moore graph at diameter (m−1)/2. Rational Pythagorean unit points cannot supply these periodic angles literally: a periodic point on the unit circle for squaring is a root of unity, and the only roots of unity in Q(i) are ±1,±i. The connection travels via the address geometry, not via a shared rational periodic orbit.

For N=2^(2^j)+1 and every divisor d>1, the least k with 2^k=±1 mod d is 2^j: 2^(2^j)=−1 mod d and the ordinary order is a power of two, hence precisely 2^(j+1). Thus F₅ compositeness is invisible to folded period: N=4294967297 gives length 32 on every nonzero address modulo sign. It shows instead in the invariant gcd layers d=641,6700417,4294967297 (effective denominators). In particular a Fermat-prime proof based only on uniformity of this clock cannot work. The quadratic c=−2 golden 2-cycle is precisely the folded denominator-5 clock.

The five-vertex tournament contributes its ten *unordered* arc positions. Connect positions iff disjoint. From n labels the degree is C(n−2,2); two intersecting positions have C(n−3,2) common neighbors, two disjoint positions have C(n−4,2). At n=5 these are exactly 3,1,0, giving the Petersen graph and its unique two-hop rule. For n=4 one gets only the three twin seams (disconnected); for n≥6 there are triangles. Each Petersen edge consists of two disjoint duads and a unique unused label; this is the quartet to quintet handoff, giving 5·3=15 Petersen edges. The source tournament's arrow signs are independent decorations; full A₅ cannot preserve a choice of arrow signs, since (12)(34) stabilizes {1,2} but flips it. Hence Petersen compresses incidence, not the Hamiltonian path count of the tournament. The golden Platonic transport is exact for the dodecahedron: its antipodal quotient is the hemidodecahedron with Petersen skeleton. Its dual is the icosahedron. Only this pair uses pentagonal incidence in this way.

The common sorting principle is positive defect versus zero defect. The cycle/Moore condition demands unique short routes, equivalently the pairwise collision budget is zero. The Platonic inequality 1/p+1/q>1/2 asks for strictly positive spherical corner curvature; sorting by min(p,q) gives the five options (3,3),(3,4),(4,3),(3,5),(5,3), independent of how many Fermat primes there are. A nonbacktracking walk on a d-regular graph has d−1 choices after the first edge. So a literal ternary continuation would mean degree 4, not 3; at degree 3 the local selector is one incoming edge plus two legal exits. In particular the ternary tree of rational triples is not the rooted Moore ball.

## Replay
```js
let U=[['',2,1]];
const mod=(x,p)=>(x%p+p)%p;
const pp=(m,n,p)=>mod(n,p)?Array.from({length:p},(_,i)=>i).find(i=>mod(i*n-m,p)===0):p;
for(let j=0;j<=4;j++){
  const projective = U.map(([w,m,n])=>[pp(m,n,3),pp(m,n,5)].join());
  const linear=U.map(([w,m,n])=>[mod(m,15),mod(n,15)].join());
  let seen = new Set(), repeats = [];
  for(let i=0;i<U.length;i++){if(seen.has(projective[i])) repeats.push(U[i][0]); seen.add(projective[i]);}
  console.log(j,U.length,new Set(projective).size,new Set(linear).size, j===2?repeats:[]);
  U=U.flatMap(([w,m,n])=>[[w+'A',2*m-n,m],[w+'B',2*m+n,m],[w+'C',m+2*n,n]]);
}
```
Results: 0: 1/1/1; 1: 3/3/3; 2: 9/8/9; 3: 27/18/27; 4: 81/24/75. Order is word count/projective/linear.

References: [Romik on the Pythagorean tree](https://arxiv.org/abs/math/0406512), [Mihăilescu](https://doi.org/10.1515/crll.2004.048), [Hoffman–Singleton](https://doi.org/10.1147/RD.45.0497), [hemidodecahedral incidence](https://msp.org/iig/2017/15-1/iig-v15-n1-p04-s.pdf). Related in this repository: elliptic 19/37 ternary Ferrers; the 257 mirror and the F₅ affine factor; the four-vertex two-sheet seams.

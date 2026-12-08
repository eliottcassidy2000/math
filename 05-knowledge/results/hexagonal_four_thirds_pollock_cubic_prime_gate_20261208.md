# The 4/3 lattice handoff, and the exact one-singleton obstruction for four Pollock cubics

## 1. From the modular wedge to the dual triangular lattice

For m=2h+1 the elementary odd multiplication table reconstruction uses 1≤a≤b≤h, plus zeros, independent signs and transposition. It has h(h+1)/2=(m²−1)/8 entries. This is an orbit quotient with boundary stabilizers, not an exponent for multiplying matrices. For integer lattice points in a disk of radius R the corresponding exact D4 formula is
 N_square(R)=1+8I_square(R)+4 floor(R)+4 floor(R/sqrt(2)),
where I counts points strictly inside one open 45-degree sector. In the unit triangular lattice with the sixfold hexagonal Voronoi tiling (D6),
 N_tri(R)=1+12I_tri(R)+6 floor(R)+6 floor(R/sqrt(3)).
The two boundary corrections cannot be discarded when studying circle discrepancy. Unit-cell areas are 1 and sqrt(3)/2, so the bulk terms are pi R² and 2pi R²/sqrt(3); symmetry alone does not improve either remainder.

Take omega=e^(2pi i/3), L=Z[omega], delta=1+2omega=i sqrt(3). For the ordinary Euclidean dot product,
 L*=(2/delta)L; (3/2)L*=−delta L.
The first equality follows by testing the vectors 2/delta and 2omega/delta against 1,omega and checking the area. The reciprocal chart scales squared norm by 4/3. The centered odd Collatz shortcut T(x)=(3x+1)/2 has T(x)+1=(3/2)(x+1); squaring this linear scale gives 9/4. In this lattice version the composition is an honest index-three inclusion, not merely (4/3)(9/4)=3 numerology:
 delta(a+b omega)=(a−2b)+(2a−b)omega, delta²=−3.
Modulo 3^s the first map has Smith form (1,3), so has three inputs per reachable value, and two such maps have nine. This matches the single-digit and two-coordinate loss in the earlier elliptic/Ferrers work. It is a model of the centered linear branch and its matching chart; it neither certifies legal successive Collatz steps nor deduces the matrix multiplication result. The latter concerns tensor extraction, not a ratio of triangle areas.

## 2. The same 4/3 already occurs in Brady's Pollock proof

Take a reduced integral binary form a x²+2bxy+c y², with a≥c>0 and |2b|≤c. Its determinant satisfies
 d=ac−b²≥3c²/4.
Equality is possible only at (a,b,c)=(2k,±k,2k), i.e. d=3k²: the triangular lattice. Away from that exact type, integrality strengthens this to 4d≥3c²+2c−1, since a≥c+1, or c odd with |b|≤(c−1)/2, or c even with |b|≤c/2−1. Brady uses c≤sqrt(4m/3) in the octahedral argument when bounding the norm of an angle-directing binary form of determinant m. The m≡2 mod 4 sheet cannot attain equality. This is a precise spherical/Euclidean boundary in the number-theoretic estimates, but the additive improvement is not enough to replace the large analytic threshold.

The Platonic classification uses a different deficit at a vertex: 1/p+1/q−1/2, whose sign is spherical/flat/hyperbolic for the regular map types. The three flat types are (3,6),(4,4),(6,3), with triangular/hexagonal dual and the square self-dual. The positive pairs are exactly (3,3),(3,4),(4,3),(3,5),(5,3). In particular this explains “five” through curvature, not through exhaustion of Fermat primes. A possible sixth Fermat prime would be an additional constructible odd polygon size, not another solution to the local curvature inequality.

## 3. The exact Eisenstein obstruction for a single Pollock singleton

Work over F_p, p>3. Affine-normalize the cubic to F(x)=x³+Ax+B with A nonzero. Equality at distinct x,y is equivalent to
 x²+xy+y²=−A,
an Eisenstein norm conic. Its number of ordered points is p−chi(−3), since the norm is split product or quadratic-field norm. Let n_i count values having i preimages. Exactly n_2 points lie on the diagonal of the conic: F'(x)=0 gives the double-root outputs (which are distinct if two exist). Off-diagonal contributions are 2n_2+6n_3. Also n_0=n_2+2n_3 by comparing p inputs to p outputs. Thus
  n_0=(p−chi(−3))/3,
  |F(F_p)|=(2p+chi(−3))/3.
The transformation R(x,y)=(y,−x−y) rotates the conic with order three, and is fixed-point-free on the nonzero level. This explains the divisor three without an asymptotic. A pure cube is different: bijective at p≡2 mod 3, not at p≡1 mod 3.

A stronger explicit selector: shift away B and put C=−A/3. Given a target v solve Z²−vZ+C³=0. The two roots are conjugate by the involution Z↦C³/Z. On the rail with p−chi(−3) choices (F_p^* if p≡1 mod 3, or the norm-C³ fiber of F_(p²)^* if p≡2 mod 3), an omitted value is exactly a root pair outside the image of α↦α³ from the corresponding source rail (F_p^* or the norm-C fiber). Indeed x=α+C/α, with f(x)=α³+(C/α)³. On the other rail cubing is bijective (source group size prime to 3). Any fixed point Z²=C³ lifts using α=Z/C, including norm-C in the inert case. After dividing by any fixed source point cubed, the two nontrivial cube cosets on the first rail are exchanged by inversion; choosing either gives a one-to-one parametrization of the omitted values. The orientation choice is analogous to the quadrant/wedge marks; the image size itself has forgotten it.

The four noncube Platonic cubics (tetrahedral, octahedral, icosahedral, dodecahedral) all have nonzero depressed linear coefficient at p>5. The common omissions at 19,23,37 are 6,8,12; the exceptional tiny rails p=5,7 can be evaluated directly for octahedra and have 2 misses at each, giving 3+5=8 to complement the 23 chart. Since the image has more than half the field, *two* freely chosen singleton residues cover everything by A intersect (v−A). This is only unbounded modular coverage. The real size of both indices has to be certified, as Basak et al. do with restricted Fourier sums. For six reflected summands plus one singleton, if the three pair coefficients are multiples of p, their geometry cannot repair one of the omitted residue classes. For a fixed finite bank of such predetermined centered prime guards, choose a missed residue for each and apply CRT; infinitely many targets miss all the gates. This does not rule out adaptive primes, a center that changes the residue condition, or using prime powers at 2 and 3.

Exact half-center reduction shared by all five:
 P(c+1+a)+P(c−a)=P(c+1)+P(c)+2P''(c+1/2)T_a.
The coefficient of T_a in the five families (tetra,cube,octa,ico,dodeca) is 2c+3, 12c+6, 8c+4, 30c+5, 54c+9. Three pairs give a universal triangular-number residual before the size restriction on offsets. For octahedra this reduces seven terms to choosing one singleton and a center, to make that remainder integral and small. For five tetrahedra a two-pair reduction instead leaves T_a+T_b; 8D+2=(2a+1)^2+(2b+1)^2. This is a square-lattice shell rather than the triangular-lattice finite-field selector, and it has a genuine further arithmetic obstruction, not simply a discrepancy bound. Tetrahedral P itself has the two 2-adic/3-adic lanes: x=2u+1 makes P(x) a bijective polynomial of u on Z₂ (derivative odd, mod 2 equals u+1). For x=3u+j, j=0,1,2, P is a polynomial integral over Z₃ with derivative 1 mod 3 and initial map u+constant mod 3, so is also bijective in u. Selecting compatible residues at a fixed 2–3 scale is possible; choosing a center, singleton and admissible *two-square* shell uniformly is not yet done.

## 4. What is already decided and what remains

The literal 13 and 21 assertions are false, with 95 requiring 15 icosahedra and 79 requiring 22 dodecahedra. Basak–Dong–Saettone–Zaharescu prove 15 and 22 are the sharp universal budgets. The cube budget 9 is classical. Brady's seven-octahedral theorem is for n>exp(10^7), while the universal seven and five tetrahedron targets are not established here. The cubic affine/Eisenstein lemma identifies why five universally surjective prime selectors do not drop out of the family symmetry.

F_5 is the sixth Fermat number, not a sixth Fermat prime: 2^32+1=641·6700417. Indeed 641=5·2^7+1=5^4+2^4 gives 5^4·2^28=1 and 5^4=−2^4 mod 641. No proof that all F_j (j>5) are composite follows. A geometric detector works in this instance: the Eisenstein norm-one conic modulo 641 has 642 points (inert) and modulo 6700417 has 6700416 points (split); CRT gives their product rather than the F_5+1 that an inert prime of that size would force. By contrast the folded doubling period at F_5 is 32 even on nonunit layers, so common period alone is blind to this difference.

```js
const mod=(n,p)=>(n%p+p)%p;const inv=(a,p)=>Array.from({length:p},(_,i)=>i).find(i=>mod(a*i,p)===1);
const leg=(a,p)=>{a=mod(a,p);return a===0?0:Array.from({length:p},(_,i)=>mod(i*i,p)).includes(a)?1:-1};
const F=[(x,p)=>x*(x+1)*(x+2)*inv(6,p),(x,p)=>x**3,(x,p)=>x*(2*x*x+1)*inv(3,p),(x,p)=>x*(5*x*x-5*x+2)*inv(2,p),(x,p)=>x*(9*x*x-9*x+2)*inv(2,p)];
const caseData=[7,11,13,17,19,23,37,41,43,641].map(p=>[p,F.map(f=>p-new Set(Array.from({length:p},(_,x)=>mod(f(x,p),p))).size),(p-leg(-3,p))/3]);
for(const [N,k,f] of [[95,15,x=>x*(5*x*x-5*x+2)/2],[79,22,x=>x*(9*x*x-9*x+2)/2]]){let d=Array(N+1).fill(Infinity);d[0]=0;for(let n=1;n<=N;n++)for(let j=1;f(j)<=n;j++)d[n]=Math.min(d[n],d[n-f(j)]+1);if(d[N]!==k)throw new Error("bad minimum");}
console.log(caseData);
```

Sources: [Brady](https://arxiv.org/html/1509.04316) §§1,5,6; [Basak–Dong–Saettone–Zaharescu](https://arxiv.org/html/2608.08019v1) §§1,9; [elementary exposition of the 9/4 bound](https://eccc.weizmann.ac.il/report/2026/281/); [Conrad on Fermat factors](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf). Related: [19/37 elliptic ternary Ferrers](elliptic_19_37_ternary_ferrers_20261208.md), [Fermat F5 tournament factors](fermat5_tournament_factor_and_affine_break_20261208.md), [the polynomial 23 / golden closes](orthogonal_prime_moves_pollock_moore_20261208.md).

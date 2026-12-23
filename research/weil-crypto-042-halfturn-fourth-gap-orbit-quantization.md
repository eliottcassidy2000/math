# Half-turn fourth defect: exact 96/192 quantization and twisted self-reflection classes
Session 042. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000042-pke-from-mod2-mod3-prf/README.md) only; independent cyclic geometry.

Let n=2k and A contain exactly one of x,x+k. Write g=2*1_A−1 with g(x+k)=−g(x). Let J(Q)=number of translates of a lifted four-position pattern Q into A minus number for its reflected pattern. The fourth shore gap Δ4=(1/2)sum of J(0,u,v,w)^2 over ordered triples modulo n.

**Theorem.** Every half-turn selector has Δ4 divisible by96, and if k odd, divisible by192. More precisely, for each translation class [Q] of four distinct positions in Z/k with trivial stabilizer, choose any lift; then
Δ4 = 96 sum_[Q] J(Q)^2.
There is no contribution from a nontrivial stabilizer. Signs of J depend on the four lift choices, magnitude does not. Non-self-reflected quotient classes contribute paired 192J². The only self-reflected free classes that can contribute are the twisted antipodal classes, counted exactly floor((k−2)/4) for even k and none for odd k.

Proof. Expand product of four indicators as (1+g)/2. Its odd-degree g sums vanish by half-turn; pair-degree sums are reflection-even; so J = (C4(g,Q)−C4(g,−Q))/16. Flipping the lift of one chosen vertex by k flips this difference's sign. If two positions share the same quotient address, their product in the g correlation collapses to ±1 and leaves a reflection-even pair correlation, hence J=0.

For a 4-subset in Z/k of translation stabilizer size h, there are 4/h anchored translates and 3! orderings of the other three positions; the three offsets have 2³ independent lifts. The factor1/2 in Δ4 therefore gives weight96/h per quotient orbit. Possible h are1,2,4. If h=4, translation by k/4 permutes the quotient positions but changes total lift sum by k, hence an odd number of half-turn flips, so C4 must vanish by translation invariance. If h=2, choose lifts a,a+k/2,b,b+k/2. Reflection about axis c=a+b exchanges a,b and the shifted pair with exactly two half-turn flips, even, so J=0. Thus only free classes contribute, each weight96.

On a free self-reflected quotient class, choose reflection x->c−x modulo k and integer lifts x_i. The total parity of lift flips is (4c−2sum_i x_i)/k modulo2 (integer because reflection permutes the quotient). If k odd, choose lifts in the even subgroup of Z/2k and the reflection axis there too, so no flips; hence J=0. If k even and the reflection has no fixed position in Q (two swapped pairs), each pair has sum c modulo k; total flip parity even. If fixed positions occur, both fixed antipodes must occur since the set has size4. The other two form one swapped pair. Sum_i x_i≡2c+k/2 (mod k) and flip parity odd. Thus the only possible twisted free shape is, after translation, {0,k/2,y,−y}, with y≠0,k/2; when k divisible4 exclude y=k/4,3k/4 since then h=4. For a free class the reflection axis is unique (two axes compose a nontrivial translation). Two normalized shapes differ exactly by y->±y or ±y+k/2; each allowed orbit has size4. Count (k−2−2*[4|k])/4=floor((k−2)/4). Every other self-reflected class has zero J. Reflection exchanges other classes in pairs of equal |J|. QED.

Exact replay: 200 selectors at each k=6…15, compare direct convolution fourth gap to the quotient-orbit formula, and test all nonfree/self-reflected exclusions:
[{"k":6,"orb":3,"bad":0,"hbad":0,"sbad":0},{"k":7,"orb":5,"bad":0,"hbad":0,"sbad":0},{"k":8,"orb":10,"bad":0,"hbad":0,"sbad":0},{"k":9,"orb":14,"bad":0,"hbad":0,"sbad":0},{"k":10,"orb":22,"bad":0,"hbad":0,"sbad":0},{"k":11,"orb":30,"bad":0,"hbad":0,"sbad":0},{"k":12,"orb":43,"bad":0,"hbad":0,"sbad":0},{"k":13,"orb":55,"bad":0,"hbad":0,"sbad":0},{"k":14,"orb":73,"bad":0,"hbad":0,"sbad":0},{"k":15,"orb":91,"bad":0,"hbad":0,"sbad":0}]
No discrepancies. The old 6-rail family Δ4=16(n−6)=96(k/3−1) and KK family Δ4=48(n−10)=96(k−5) now land on the exact integral fourth-orbit lattice. If k odd both are necessarily multiples192. The aspiring sharp two-rail lower bound translates to a minimum squared norm of this signed free four-pattern bank. This theorem supplies a nontrivial quantization and parity classification, but does not prove that global minimum conjecture.

The 42nd pinned heading echoes mod2/mod3; the geometry here is independent. Its 96=4!*4 and192=4!*8 are explicit anchoring/lift/reflection factors, not an unexplained number echo.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-041-periodic-boundary-flip-fourth-defect.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-028-petersen-binary-matching-syntheme-banks.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-036-triple-correlation-chirality-shore-moment.md
- Classical reflected selector: https://arxiv.org/abs/math/0603415

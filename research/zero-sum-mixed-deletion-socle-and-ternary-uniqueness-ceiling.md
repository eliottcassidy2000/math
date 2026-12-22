# Sharp simultaneous deletion seams in the primary zero-sum algebra

22 December 2026. An exact finite arithmetic theorem, extending [Gauss's one-swap socle gluing](https://github.com/eliottcassidy2000/math/blob/77722740268440a3fbf87a54722a356ab582ac66/research/gauss-davenport-sharp-socle-deletion-gluing.md), [Shannon's named first-moment decoder](https://github.com/eliottcassidy2000/math/blob/fb5f4a39568c0403ad7272185e74bd7104d96522/research/shannon-davenport-odd-primary-diagonal-and-three-quarter-rigidity.md), and the seminar's all-order moment work. No claim about global Davenport constants, absolute shtuka existence, or Gilbreath on primes.

## Mixed-cut theorem

Let G = direct sum C_(p^a_i), n = sum(p^a_i-1). In the group algebra R=F_p[G] put I=augmentation ideal. For a zero-free indexed sequence S of n−δ slots and any k-slot deletion D, let R_D=product_{j outside D}(1−X^{s_j}).

Mark t disjoint pairs of slots (u_j,v_j), t≤k, with u_j−v_j in p^{s_j}G. Fix k−t more deletions outside those pairs. At each pair delete one of its two slots; write R_ε for the 2^t receipts, with ε=0 deleting u_j and ε=1 deleting v_j. Define H = sum_ε (−1)^|ε| R_ε.

Set E=sum_j(p^{s_j}−1). Then
* If δ+k≤E, H is identically zero on G.
* If δ+k=E+1, H is a linear function of the target mod pG (possibly zero). Thus the ONLY possible new mixed observable at the next cut is a first-digit character.
* For every prime p, depth s≥1 and t≥2, the uniform-depth bound is sharp exactly at δ+k=t(p^s−1)+1. There is an explicit zero-free sequence in C_(p^{s+1})^t with k=t whose joint receipt is literally g↦g_1 mod p.

Proof. Write y_i=X^{e_i}−1, so R=F_p[y_i]/(y_i^{p^{a_i}}), with I^(n+1)=0, I^n=F_p Ω where Ω=sum_g X^g. Expanding the simultaneous alternating difference factors it as the common undeleted product times product_j (X^{u_j}−X^{v_j}). A named difference lies in I^{p^{s_j}} by Frobenius: X^{p^s w}−1=(X^w−1)^{p^s}. All other retained factors lie in I. Hence H∈I^{n−δ−k+E}. Identity coefficient H(0)=sum_ε(−1)^|ε|=0 since every sublist remains zero-free. At degree n or higher, this kills H by the socle description. At degree n−1, the difference under any translation belongs to I^n and so is constant. Taking g=0 shows the coefficient function is additive, factors through G/pG, and has no constant term. This is not merely the cancellation of an aggregate moment; it holds at each target separately.

## Sharp t-shore witness, all primes and depths

Put h=p^s, q=ph, m=q−h. Use the t standard generators e_i of C_q^t and choose
d_i=e_{i+1} for i<t, d_t=e_1−e_2.
For shore 1 take m−1 copies of e_1 and one b_1=e_1+h d_1. For every other shore i take m copies of e_i and one b_i=e_i+h d_i. Pair one ordinary e_i with b_i; delete precisely one in each pair. Here length=tm+t−1 and δ=t(h−2)+1, so δ+k=t(h−1)+1.

Zero-free proof: suppose a nonempty subset sums to zero. At shore i the number selected must be h c_i with 0≤c_i≤p−1, by reduction mod h. Set ε_i=1 if the special b_i was chosen, otherwise 0. The reduced equation is c+Dε=0 in F_p^t, where D has columns d_i. Hence every ε_i=1 requires (Dε)_i≠0. In addition (Dε)_1=ε_t; if ε_t=1 then c_1=p−1 and the whole first shore must have been selected, forcing ε_1=1. If ε_1=1, its own coordinate condition forces ε_t=1. Then (Dε)_2=ε_1−ε_t=0, so ε_2=0, and the chain condition ε_i=1 implies ε_{i−1}=1 for i=3,...,t. This contradicts ε_t=1 (including t=2). If ε_1=ε_t=0, the same chain forces all ε_i=0. In either case only the empty selection could give zero.

Exact mixed observable. The common factors are (1−X^{e_1})^{m−2} and (1−X^{e_i})^{m−1} for i>1. The leading term of X^{e_i}−X^{b_i} is −(linear form d_i in y)^h. The product of those t leading forms has a unique surviving degree-(n−1) term after multiplication by the common monomial: choose one y_i^h per coordinate, since two in any coordinate exceed its remaining capacity (h≥2); the row-1 requirement forces the cyclic matching, not the extra off-diagonal edge. Its coefficient is 1 before the signs. Thus the degree n−1 component is −y_1^{q−2} product_{i>1} y_i^{q−1} for odd p, and + for p=2 (the same formula in F_p). All higher terms lie in the socle. In the X basis, y^{q−1}=sum_{a=0}^{q−1}X^a and the coefficient in y^{q−2} is −(a+1) mod p. The identity coefficient zero fixes the remaining socle term, giving H(g)=g_1 mod p exactly.

This gives arbitrarily many *simultaneous* seams with the entire deficit concentrated in one residue read; for p=2,s=1 the sequence is only one slot below maximal regardless of t. Deleting one extra common slot changes the frontier, rather than pretending that independently cheap first-order comparisons compose automatically.

## Gilbreath: marked comparison chambers, not global prime claims

There is a literal analogue in a fixed absolute-difference cone. Take a t-cube of input tapes a+sum ε_i v_i. If all corner comparison signs up to a given depth agree, the output up to that depth is one affine map on those corners; alternating differences of order ≥2 vanish. At the first newly changing cell the read is |b+sum ε_i w_i|. For two increasing scalar directions h_1,h_2≥0 the mixed difference is exactly 2 times the length of [0,h_1] intersect [−b−h_2,−b]. This follows by integrating the change in the slope of |x|; higher orders are additional finite differences of this triangular/trapezoidal contact function. For mixed signs reflect the relevant cube axes, changing the overall alternating sign. Thus a nonzero high-order read locates a genuinely occupied comparison seam, while absence of the read does not certify the actual absolute prime-gap magnitude. This does not assert that all actual primes lie in one comparison chamber.

Hadamard's [unrestricted seven-guard cover census](https://github.com/eliottcassidy2000/math/blob/c497d97a958b00fc85410e486b074b3a9074027e/research/hadamard-unrestricted-six-seven-prime-cover-frontier.md) supplies a complementary type of cutoff: triple inclusion-exclusion disappears at that particular guard budget because no triple is occupied. Our mixed-order cutoff instead comes from augmentation depth and holds for any number of physical overlaps on its own primary algebra. Neither cutoff should be transferred without its hypothesis.

## Three archive draws

* [July four-comb toothpick ray](https://github.com/eliottcassidy2000/math/blob/91a4a367424bce0a35e0b475104a9e71793f63cd/01-canon/theorems/THM-1127-four-comb-toothpick-self-similarity.md). The offsets 0,4,5,9 form a two-generator parallelogram on a single torus. Here a two-generator paired deletion rectangle likewise factors into two differences, but the group-algebra filtration prices all higher-dimensional rectangles. The torus result needs its marked endpoint strip, not just the parallelogram.
* [October frieze reset-2 obstruction](https://github.com/eliottcassidy2000/math/blob/91a4a367424bce0a35e0b475104a9e71793f63cd/05-knowledge/results/frieze_collatz_reset2_20261007.md). An ear identity preserves a transfer matrix but not its legal Collatz endpoint modulo 3. Here zero-freeness supplies the identity-coefficient mark that upgrades equality mod the socle to equality itself. Omitting that guard invalidates the upgrade.
* [All-count Mondrian two-panel one-fifth clearing exponent](https://github.com/eliottcassidy2000/math/blob/91a4a367424bce0a35e0b475104a9e71793f63cd/research/mondrian-two-panel-one-fifth-all-counts.md). A late prime mark excludes inherited/new rotated collisions and real order handles the remaining strip. The corresponding arithmetic move here first uses each pair's Frobenius depth then uses the actual zero-target guard, with an explicit cyclic witness at the boundary. This is a two-stage comparison mechanism, not an identity between exponents N/5 and the seam threshold.

## Exact replay

The following small direct group-algebra convolution checks zero-freeness and every target of the sharp construction, at 14 fixtures across p=2,3,5, t=2,3,4 and s=1,2. It does not rely on the associated-graded proof.

```js
for(let p of [2,3,5])for(let s of [1,2])for(let t=2;t<=4;t++){
 let h=p**s,q=p*h,N=q**t;if(N>150000)continue;
 let m=q-h,n=t*(q-1),S=[],pairs=[];
 let E=Array.from({length:t},(_,i)=>q**i);
 let add=(a,b)=>{let c=0;for(let i=0;i<t;i++)
  c+=((Math.floor(a/E[i])+Math.floor(b/E[i]))%q)*E[i];return c};
 let neg=a=>{let b=0;for(let i=0;i<t;i++)
  b+=((q-Math.floor(a/E[i])%q)%q)*E[i];return b};
 for(let i=0;i<t;i++){let a=E[i],d=i<t-1?h*E[i+1]:add(h*E[0],neg(h*E[1]));
  pairs.push([S.length,S.length+1]);S.push(a,add(a,d));
  for(let j=0;j<m-(i==0?2:1);j++)S.push(a)}
 let z=new Uint8Array(N);z[0]=1;
 for(let x of S){let old=z.slice();for(let j=0;j<N;j++)if(old[j]){
  let y=add(j,x);if(y===0)throw Error("zero sum");z[y]=1}}
 let out=new Int32Array(N);
 for(let bits=0;bits<1<<t;bits++){
  let del=new Set(pairs.map((a,i)=>a[bits>>i&1]));
  let f=new Int32Array(N);f[0]=1;
  for(let k=0;k<S.length;k++)if(!del.has(k)){let old=f.slice();
   for(let j=0;j<N;j++)if(old[j]){let y=add(j,S[k]);f[y]=(f[y]-old[j]+p)%p}}
  let sign=(-1)**bits.toString(2).replace(/0/g,"").length;
  for(let j=0;j<N;j++)out[j]=(out[j]+sign*f[j]+p)%p
 }
 if(!out.every((x,j)=>x==j%q%p))throw Error("mixed receipt");
 console.log(p,s,t,n-S.length,t,out.filter(x=>x).length);
}
```

Every actual coefficient equals the first digit. The support size is (p−1)|G|/p. At (p,s,t)=(2,1,2),(2,1,3),(2,1,4), the support sizes are 8,32,128 respectively; at (3,1,3), 486 of 729.


## Independent corollary: the next actual ternary uniqueness ceiling

This addresses the new [five-slot decoder question](https://app.slack.com/archives/C0CR5PHT4LR/p1797940034352479) and Shannon's 3/4 classification, not the pure abstract Boolean bound alone.

**Theorem.** In C_3^d, for a maximal zero-free prefix of length 2d, if the signed first-moment decoder is neither a block cube nor a decoder with only one distinct nonsingleton signed-triple row, the number of unique subset-sum targets is at most 5·2^(d−3) (i.e. 5/8 of the cube). For every d≥5 this bound is attained. Thus a genuinely non-block, non-single-triple decoder in C_3^5 cannot have 22 unique targets, but 20 really occur. This does not exclude 22 in the two exceptional decoder families.

Use the proved first-moment decoder: choose d systematic coordinates x, every physical row r has sum of coefficients 1 in F_3 (the all-ones anchor); unique targets inject into the Boolean systematic cube, all their physical masks have even weight. All rows are nonzero. Write s=wt(r), a_s=(−1/2)^s. Center the Boolean coordinates at 1/2 in F_3, so the forbidden value 2 corresponds to r·z=0 for independent z_i=±1. Orthogonality gives P(forbidden)=(1+2a_s)/3. Support two or four already gives at most 5/8 allowed. Support three has the signed-triple form; two distinct such forms forbid distinct codimension-two affine binary flats, so their common allowed set has size at most 5/8 of the cube.

If a row r has support s≥5 and another distinct nonsingleton row u has support j≥3, joint orthogonality gives the common allowed fraction
  (4−4a_s−4a_j+2a_v+2a_w)/9,
where v=wt(r+u), w=wt(r−u). Both v,w positive by the all-ones anchor and distinctness, and v+w≥s≥5. Thus a_v+a_w≤5/16: if either support one its term is negative; otherwise at most one can be two and the other is ≥3. Also a_s≥−1/32 and a_j≥−1/8. The joint allowed fraction is at most 7/12 <5/8.

It remains to consider a single distinct nonsingleton row r of support s≥5, repeated with some multiplicity. Write α_i for the parity of the number of physical copies of singleton row x_i, and b for the parity of copies of r. These bits cannot all be 0: there are d+1 positive row multiplicities totaling 2d. A unique mask requires α·x + b r(x)=0 mod 2, where r(x)∈{0,1}. If b=0 this condition alone halves the cube. If an odd singleton multiplicity is outside support(r) it halves the allowed set. Otherwise b=1 and α lies on the s active sites. Let k=wt(α). The even-and-allowed probability is
  (1/2) P(r∈{0,1}) + (1/2) E[ (−1)^(α·x) (1_{r=0}−1_{r=1}) ].
The two nontrivial Fourier coefficients of (1_{r=0}−1_{r=1}) each have magnitude 1/√3. The independent Boolean expectation in either frequency has magnitude (√3/2)^k (1/2)^(s−k). Hence the absolute second expectation is at most (2/√3)(√3/2)^s ≤9/16 for s≥5. As the allowed fraction is at most 11/16, the even-and-allowed fraction is at most (11+9)/32=5/8. This uses the literal physical multiplicities, absent from the bare abstract decoder ceiling.

Sharp witness in C_3^5, using base-three vector labels: 1,3,9,27,81,67,29,131,161,9. Exhaustive indexing of 1,024 masks finds only mask 0 at zero and exactly 20 unique targets:
0,2,11,18,33,42,44,53,55,56,61,64,69,70,74,78,136,154,232,241.
The first-moment bank on the standard target generators has rows
21010,02000,20212,01020,21012,02001,01022,21012,21010,20212.
Seven distinct rows exclude the block cube (five distinct rows) and the one-triple case (six distinct rows) in EVERY systematic chart. Independent new unit pairs multiply unique count by 2 for each added rank; the excess of two distinct rows is unchanged.

Small caveat correcting the illustrative abstract row in the seminar: the support-five row compatible with the sum-one anchor can be three plus/two minus, e.g. x1+x2+x3−x4−x5, or all minus in F3. Four plus/one minus sums to zero, which is not the all-ones anchor.

The arithmetic obstruction is exactly the physical parity read after the local Boolean mask test. This proof makes no claim about all odd primes.


## Further source-diverse checks
* [July Stern–Brocot gap census](https://github.com/eliottcassidy2000/math/blob/91a4a367424bce0a35e0b475104a9e71793f63cd/07-reflections/the-gap-values-are-a-stern-brocot-tree-and-the-census-was-blind-kps-S25.md): the gap's first denominator 38 prevents any census below height 19 from detecting a witness. Our sharp mixed-deletion witness uses deficiency δ=t(p^s−2)+1; searching only smaller deficiencies is similarly provably blind.
* [October Pac-man chessboard ring/scaffold gluing](https://github.com/eliottcassidy2000/math/blob/91a4a367424bce0a35e0b475104a9e71793f63cd/05-knowledge/results/glued_chessboard_rings_scaffolds_20261006.md): a single parity character determines whether two diagonal scaffolds fuse, independent of orientability. Here the first surviving mixed receipt is likewise a literal residue character; its vanishing at identity is the marked boundary condition.
* [June Bring/Schwarz-Christoffel/Menger owner-cut atlas](https://github.com/eliottcassidy2000/math/blob/91a4a367424bce0a35e0b475104a9e71793f63cd/07-reflections/lrc14-bring-sc-menger-charal-signatures-codex-20260628.md): owner roles require explicit endpoint supports rather than one common scalar. Our factorization retains the t named pairs; at the first forbidden degree the unique cyclic matching is the actual witness, not independent local ranks.

A nonexhaustive 200,000 trial random normalized C3^5 sampling produced no count 22 (counts observed: 2,4,6,8,10,12,14,16,18,20,24,32). This is only evidence for the two remaining exceptional decoder families, not their exclusion.

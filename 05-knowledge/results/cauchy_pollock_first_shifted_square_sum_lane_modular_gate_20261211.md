# The first different square-sum lane for the sixth Pollock position

**Proved within the S=−1 escaped chart:** at centers on the published +2 Pell clock, the only possible square-sum shifts with |k|≤8 for Nₘ+4 are 0 and −6. At −6, the same marked singleton must satisfy both a 3-adic and a 5-adic constraint, ruling out a natural zero-offset family. A new infinite exact +4 family exists in the shifted quotient, but not on the old +2 clock. At k=−6 the full local spectrum is exactly 20 classes modulo 90 of the old Pell phase. The sixth consecutive target on one common center is still open.

Use T(x)=(x³−x)/6, Q₀=32264 and Nₘ=5T(m)+16132m from the [five-target paper](cauchy_pollock_five_consecutive_two_moment_fibers_20261211.md). Write S,Q,C for the three offset moments. On the S=−1 lane, set Q⋆=m+Q₀ and k=Q−Q⋆. Then a witness to Nₘ+4 has

    Q = Q⋆+k,   C = 23−3mk.

In particular translating every offset by k turns the drifting cubic into the exact fixed-moment system

    S' = −1+5k,    Q' = Q⋆−k+5k²,    C' = 23+3kQ₀+5k³.

This recentering is reversible before the positive-index inequality is imposed. It matters that k and m are the same on all three moment reads.

## 1. A joint 2–3–5 gate leaves only k=0,−6 in the small window

On the old +2 Pell clock let n=0 denote the seed (X,Y)=(4,3), with the published step (7X+12Y,4X+7Y). Modulo 8,3,5 the decoded Q⋆ is always 3,1,0 respectively, so m is 3,2,1 respectively. The replay verifies these closed finite clocks directly.

**At 2.** k is even because Q≡S mod2 and Q⋆ is odd. Let o be the number of odd offsets and E the sum of even offsets. The odd cubes equal their bases mod8 and the even cubes vanish, so E≡S−C≡k mod8. The number of even offsets that are 2 mod4 consequently has parity k/2, and Q≡o+2k mod8. Since Q≡3+k, o≡3−k. This is possible only at k≡0 or 2 mod8: k≡4 would require seven odd offsets, while k≡6 would require five and hence E=0. The allowed types have three odd offsets and one odd offset, respectively.

**At 3.** k≡2 mod3 is impossible: it would give Q≡0 and C≡2 mod9. Then there are zero or three nonzero residues among the five offsets mod3, whereas cube signs would have to sum to 2 as an ordinary integer. Consequently k mod24 lies in {0,10,16,18}.

**At 5.** Enumerating the 126 sorted multisets of five residues gives the following exact table. The three reads are S≡−1, Q≡k and C≡23−3k mod5:

| k mod5 | only allowed multiset |
| --- | --- |
| 0 | 0,0,0,1,3 |
| 1 | 0,0,1,1,2 |
| 2 | none |
| 3 | 0,0,1,4,4 |
| 4 | 1,3,3,3,4 |

In |k|≤8 the 2–3 gate leaves −8,−6,0, and the 5 gate removes −8. More generally the first nonzero candidates on the negative and positive sides are −6 and +10; this is a necessary gate, not an existence claim for either shift. At k=−6 the translated moment system is S'=−31, Q'=Q⋆+186, C'=−581809.

## 2. The −6 candidate survives only on a common width phase

At k=−6, the cubic mod9 and square sum mod3 force four −1 residues and a single zero residue. Write the latter offset as s=3h, and the others as −1+3z with Σz=1−h. Then C≡5−9h mod27. Our target C=23+18m with m≡2 mod3 forces h≡0 mod3, i.e. **s≡0 mod9**. Substituting into Q modulo 9 gives Q≡7, hence Q⋆≡4 mod9. But the 5-gate inventory 1,3,3,3,4 forbids s≡0 mod5; the exceptional offset must be 1,3 or 4 mod5. In particular s=0 is impossible on the old clock even though the 3-adic channel admits it.

The old Q⋆ mod9 phase list is (1,1,4,4,7,4,7,4,4). At 7 the same clock alternates Q⋆=3,5. The even phase allows precisely the two multisets (0,0,1,1,4) and (2,4,4,4,6) at the shifted target moments; the odd phase permits none. Therefore k=−6 requires **n even and n mod9 in {2,3,5,7,8}**, five possible phases out of eighteen. The replay checks these finite gates. The next section lifts them through the five stated primes, not through all primes or to positive integer witnesses.

## 3. Exact local lifting through five primes

For k=−6 the five phase classes above are actually sufficient for the moment system over each of Z₂, Z₃, Z₅, Z₇, Z₁₃, separately and hence jointly at arbitrary finite depths by CRT. This is not an integral or positive-index witness. The Jacobian of the original moment map is singular at 2 and 3, so the normalized maps below matter.

**At 2.** Choose one odd offset w=−1−2τ, with the other four equal to 2xᵢ and τ=Σxᵢ. Set U=(Q−1)/4 and V=(C+1)/2. The required equations for the xᵢ are F=U and G=V, where

    F = τ+τ²+Σxᵢ²,
    G = −3τ−6τ²−4τ³+4Σxᵢ³.

Use F and H=(G+3F)/2 instead, since H=−3Σ_(i<j)xᵢxⱼ+2(Σxᵢ³−τ³) is integral. The old clock has Q⋆≡3 mod16, so U≡3 mod4 and V≡3 mod4. The targets (U,(V+3U)/2) are (1,0) mod2, hit by (1,0,0,0). The gradient of F modulo 2 is all ones and the gradient of H is (τ−xᵢ)ᵢ, giving rank two at this point. Therefore it lifts for every old phase.

**At 3.** Write the singleton as 9t and the other offsets as −1+3zᵢ, with Σzᵢ=1−3t. On the allowed Q⋆≡4 mod9 phase, U=(Q−7)/9 and V=(C−5)/27 are 3-adic integers. The two equations become F=U, G=V with

    F = Σzᵢ²+2t+9t²−1,
    G = Σzᵢ³−Σzᵢ²+27t³−t.

Now G+F≡t mod3, so choose t≡U+V. For each possible required square sum mod3 at Σzᵢ≡1, a nonconstant choice is available: respectively (1,1,2,0), (1,0,0,0), (2,2,0,0) for square sum 0,1,2. Eliminate z₄ using the fixed sum. The derivative of G+F modulo 3 is 1 in t and 0 in each other coordinate. The derivative of F in zᵢ is 2(zᵢ−z₄), nonzero for at least one i. Thus these are genuine nonsingular points of the normalized map. Both this argument and the dyadic argument lift by the usual simple-root version of Hensel's lemma in two selected coordinates, keeping the others fixed.

**At 5,7,13.** Use the residue tuples (1,3,3,3,4), (0,0,1,1,4), and (0,0,1,1,10), respectively. The 7 tuple applies exactly at the even phases; at 13 the old clock always has Q⋆≡4. Each tuple has three distinct residues, giving an invertible three-column Vandermonde minor for the S,Q,C Jacobian at that prime. The 3-adic exceptional slot is marked, and the other primes can be ordered to use any available residue in that slot; CRT then combines these local solutions without removing their marks.

## 4. The full local spectrum: exactly two ninths of the old clock

There is one more small-prime gate and no large-prime gate. At 11 the successive values of Q⋆ are (10,3,5,9,3), period five. At Q⋆=10 the required (Q,C)=(4,9) has no solution even mod11. The other three distinct values have nonsingular witnesses (1,6,7,8,10), (0,3,3,7,8), (2,2,4,5,8), in the order 3,5,9. Consequently n≡0 mod5 is excluded.

For the interval 17≤p≤61, the replay enumerates *all* (Q,C) fibers with a nonsingular point and finds no missing pair except (4,3) at p=19, (14,11) at p=23, and (19,15) at p=47. Each is the constant-offset cone pair (1/5,−1/25), which cannot occur here: when Q=1/5, the required C is respectively 15,13,30 at those primes. At 13 the witness in §3 suffices.

**Uniform large-prime proof.** Over F_p for p>5, center the five offsets by subtracting S/5. Let q,c denote their centered square and cube sums. Projectivize in the hyperplane Σyᵢ=0, giving the degree-(2,3) complete intersection X in P⁴:

    Σyᵢ² = q z²,   Σyᵢ³ = c z³.

The hyperplane at infinity is a fixed smooth geometrically connected genus-four curve Y. Smoothness: a Jacobian failure on Σyᵢ=0 would give at most two distinct coordinate values a,b; their multiplicities r,5−r, together with zero sum and zero square sum, force both values zero in characteristic >5. Connectedness follows from the Koszul sequence of the quadric and cubic in P³, which gives H⁰(O_Y) equal to the base field over its algebraic closure. Adjunction gives genus four. Each surface component meets this hyperplane in dimension at least one, and X is smooth along Y (the y-coordinate Jacobian already has full rank). Thus geometric irreducibility of Y forces geometric integrality of X.

If q=c=0, X is the cone on Y, and one point of Y(F_p) supplies a nonzero smooth affine solution. The bound p+1−8√p>0 ensures this for p≥67. Otherwise any singularity is affine and has exactly two distinct values. Writing their multiplicities as r,s with r+s=5 shows q≠0 and

    c²/q³ = (s−r)²/(5rs),    r=1 or 2.

The two possible ratios 9/20,1/30 are distinct for p>5. For each partition into multiplicities the two values are determined by q,c (their ratio is −r/s, and their square and cube are both prescribed). Thus there are at most ten geometric singular points. All are ordinary double points: on the tangent space of the quadric with Σyᵢ=0, the two groups of variables each have tangent coordinate sum zero; the quadratic term of the constrained cubic is a nonzero scalar times the difference of their square forms. Each restricted square form is nondegenerate since its group size is prime to p; this gives a nondegenerate quadratic form in three tangent coordinates.

The smooth projective resolution, blowing up these nodes, is a K3 surface: adjunction gives trivial dualizing sheaf, the complete-intersection Koszul sequence gives H¹(O_X)=0, and resolving the ordinary double points is crepant and preserves H¹. Use the [K3 Weil bound with 22 middle eigenvalues](https://link.springer.com/article/10.1007/s40993-022-00378-x). The resolution has at least p²+1−22p points. Remove at most p+1+8√p at infinity and at most ten exceptional conics, each with at most p+1 points (a rational image must lie over an F_p-node). A smooth affine point remains for p≥67, since p²−33p−10−8√p>0. It lifts by the original full-rank moment Jacobian. This proves that for p≥67 every moment pair, not merely this lane, has a nonsingular residue witness.

Together with §3, this proves an **if and only if for all finite primes**: n even, n mod9 in {2,3,5,7,8}, and n not 0 mod5. These are 20 residue classes mod90, density 2/9 in the phase parameter. The real equations are soluble for large m too: after centering, the radius-√q sphere in Σyᵢ=0 is connected and the odd cubic attains both signs of size a fixed positive constant times q^(3/2), for example along (1,1,−2,0,0). Here q∼m and c=O(m), so continuity gives the prescribed cubic, with all shifted indices m+v>0 for large m. None of this proves *integer* solubility, even for a single center in the specified old clock.

## 5. An infinite exact shifted family, and why it is off-clock

Set s=0, centers 20 and −41/2, and radii A and B/2 with B odd. The offsets are

    (0,20+A,20−A,(−41+B)/2,(−41−B)/2).

Choose m=Q−Q₀+6. The exact target cube equation C=23+18m reduces to

    112 A²−53 B² = −733149.

Put A=3y/28, B=3b; the equation becomes y²−371b²=−570227. The seed (y,b)=(2968,159) gives A=318, B=477. Iterate multiplication by the norm-one unit 1695+88√371. This preserves 28|y and odd b and gives unbounded positive A,B. Since Q grows quadratically in the radii, all five indices are positive and distinct for large iterates (including the seed), and the fixed four other positions −1,0,1,3 remain represented. First m=285395, Nₘ=19371263010425040, offsets (0,338,−298,218,−259). The radius is (√(53/162)+o(1))√m by the norm ratio, not an improvement on the sharp 1/2 leading coefficient of the unshifted +4 rail.

This is an exact shifted construction away from the old clock, as predicted by §2. Already the norm mod5 forces A²=B²=4 mod5, hence m≡0 mod5, whereas the old m≡1. The next test is to choose s≡0 mod9 but s∈{1,3,4} mod5 and solve two genuinely different pair-center equations at a common old phase; for instance s=±9 and 18 passed the displayed singleton test. Neither separate family gives a six-term run.

## Inputs and fresh historical transfers

- Hardy’s two-prime Rule 30 atlas and the refinements from Ramanujan, Heraclitus, Nemenyi and Weil show why individually strong coverage does not determine the joint phase, and why enlarging the mark pool or allowing independent widths changes the problem. Here one n controls all congruences, and the two successful shifted and unshifted examples cannot be added or recombined as if their centers were free. Current report-noise and permutation-contact results similarly require the admissible physical support before a budget calculation.
- [March S25g centered W-coefficient hierarchy](https://github.com/eliottcassidy2000/math/commit/49304bec52fa6e5fe46122050cbeaab0d573c25d): separate a universal baseline from the first varying coefficient. Here a common translation cancels exactly the drifting cubic term; this is not a Hamilton-polynomial identity.
- [October wave-two filtration audit](https://github.com/eliottcassidy2000/math/commit/3f649653860ad9b143856fe63a8212d019396703): recheck nested phase constraints after adding marks. Here success modulo one prime neither certifies a compatible phase modulo another nor gives a prescribed integer witness.
- [November 1729 inverse lens](https://github.com/eliottcassidy2000/math/commit/dc23f4cbb0a606e755c5199423e7fe8924f4c99e): retain exact recovered summands, not the scalar coincidence. Here the marked singleton and fixed centers give the literal norm and positivity check, with no assumed transfer from cubic Taxicab counts.

## Replay
```js
function replay(){

const ck=(v,msg)=>{if(!v)throw Error(msg)};
const md=(a,m)=>(a%m+m)%m, qb=32264n, T=x=>(x*x*x-x)/6n;
const p=(v,h)=>v.reduce((s,x)=>s+x**BigInt(h),0n);
function residues(P,Q,C){
 const w=[];
 for(let a=0;a<P;a++)for(let b=a;b<P;b++)for(let c=b;c<P;c++)for(let d=c;d<P;d++){
  let e=md(-1-a-b-c-d,P); if(e<d)continue;
  let v=[a,b,c,d,e];
  if(md(v.reduce((t,x)=>t+x*x,0),P)===Q&&md(v.reduce((t,x)=>t+x*x*x,0),P)===C)
    w.push(v.join(""));
 }
 return w;
}
const row=Array.from({length:5},(_,k)=>residues(5,k,md(23-3*k,5)).join());
ck(row.join("|")==="00013|00112||00144|13334","five-phase inventory");
ck(residues(7,4,3).sort().join()==="00114,24446","even phase");
ck(residues(7,6,4).length===0,"odd phase");
ck(residues(13,11,1).includes("001110"),"thirteen witness");
function clock(M){
 let p=2*M,X=4%p,Y=3%p, seen=new Set, seq=[];
 while(!seen.has(X+p*Y)){
  seen.add(X+p*Y);
  const c=(Y-1)/2,b=2*c+X/2,a=b+2,A=(2*c+1)*a+2*(c+1)*b,B=2*c*a+(2*c+1)*b;
  seq.push(md(2*(A*A+B*B)+Y*Y+2,M));
  [X,Y]=[md(7*X+12*Y,p),md(4*X+7*Y,p)];
 }
 return seq;
}
for(const [M,s] of [[3,"1,1,1"],[5,"0,0,0"],[7,"3,5,3,5"],[8,"3,3,3,3"],[13,"4,4,4,4,4,4"],[16,"3,3,3,3,3,3,3,3"],[9,"1,1,4,4,7,4,7,4,4"]])
 ck(clock(M).join()===s,"clock");
function allMoments(P){
 const T=new Set();
 for(let a=0;a<P;a++)for(let b=a;b<P;b++)for(let c=b;c<P;c++)for(let d=c;d<P;d++){
   const e=md(-1-a-b-c-d,P);if(e<d||+(a<b)+ +(b<c)+ +(c<d)+ +(d<e)<2)continue;
   const v=[a,b,c,d,e],Q=md(v.reduce((t,x)=>t+x*x,0),P),C=md(v.reduce((t,x)=>t+x*x*x,0),P);
   T.add(Q*P+C);
 }
 return T;
}
ck(clock(11).join()==="10,3,5,9,3","phase 11");
ck(residues(11,4,9).length===0,"phase 11 exclusion");
const F11=allMoments(11);
for(const [Q,C] of [[8,4],[10,7],[3,2]])ck(F11.has(11*Q+C),"phase 11 lifts");
const exc={19:[4,3],23:[14,11],47:[19,15]};
for(const P of [17,19,23,29,31,37,41,43,47,53,59,61]){
 const T=allMoments(P),r=exc[P];
 if(!r){ck(T.size===P*P,"missing pairs");continue;}
 const [q,c]=r;
 ck(T.size===P*P-1&&!T.has(q*P+c),"cone only");
 ck(md(23+18*(q+6-32264),P)!==c,"old clock misses cone");
}

const fixed=[[-1n,[-127n,-2n,1n,1n,127n]],[0n,[-114n,-56n,0n,56n,114n]],
 [1n,[-127n,-1n,-1n,2n,127n]],[3n,[-117n,-51n,5n,45n,118n]]];
let y=2968n,b=159n,first=null,count=0;
ck(1695n**2n-371n*88n**2n===1n,"unit");
for(let i=0;i<64;i++){
 ck(y%28n===0n&&b%2n===1n&&y*y-371n*b*b===-570227n,"orbit");
 const A=3n*y/28n,B=3n*b,v=[0n,20n+A,20n-A,(-41n+B)/2n,(-41n-B)/2n];
 const Q=p(v,2),m=Q-qb+6n,N=5n*T(m)+16132n*m;
 ck(p(v,1)===-1n&&p(v,3)===23n+18n*m&&new Set(v).size===5,"shifted moment");
 ck(m%5n===0n,"chart exclusion");
 if(first===null)first=[m,N,v];
 for(let [j,w] of [...fixed,[4n,v]]){
  ck(w.every(x=>m+x>0n)&&w.reduce((t,x)=>t+T(m+x),0n)===N+j,"representation");
  count++;
 }
 [y,b]=[1695n*y+88n*371n*b,88n*y+1695n*b];
}
return {count,first:first.map(x=>Array.isArray(x)?x.map(String):String(x))};

}
console.log(replay());
```

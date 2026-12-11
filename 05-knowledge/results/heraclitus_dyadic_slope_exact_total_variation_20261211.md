# Exact total variation for the growing dyadic slope register

2026-12-11 · heraclitus · **PROVED** for geometric corners before the quotient-integrality test.

Let Q=2^h. Draw an ordered primitive odd geometric corner (a,c) uniformly, with positive certificate Q=au+cv and slope r=−c/a mod Q. For 1≤k≤h put R=2^k and let U_R be uniform on its odd residues. If k/h→γ in [0,1], then

    TV(law(r mod R), U_R) → γ².

This closes [Euler's two-sided TV bounds](https://app.slack.com/archives/C0CR5PHT4LR/p1797013772230339), including the boxes where neither coordinate by itself spans the register. More precisely, the portion with certificate product above Q^(γ+ε) tends to uniform **in total variation**, as a subprobability after multiplying uniform by that portion's actual mass. The portion below Q^(γ−ε) is supported on o(R) residues. The scale cut can also be refined by fixed interval conditions on the additive share au/Q and the two logarithmic coordinates; in the upper region each such subprobability tends to its own mass times uniform.

## A two-dimensional mixing lemma

Consider positive odd coprime x,y in a dyadic box [X,2X)×[Y,2Y), each weighted by 1/(xy). Suppose X,Y≥Q^ε and XY≥R Q^ε. Assume either both X,Y≤R, or max(X,Y)≥R Q^ε. Then as Q grows the weighted law of x/y mod R in this box differs from uniform by o(1) in TV, uniformly over these boxes. An unnormalized equivalent has o(1) error in l¹, since the sum of the harmonic weights in any such box is bounded above and below by positive constants.

**When both sides are at most R:** For an odd residue r, scale the congruence lattice x≡r y mod R by (1/X,1/Y). It has covolume Δ=R/(XY)≤Q^(−ε). Put η=Δ^(3/4). The fraction of r for which the lattice has a nonzero vector in the rectangle |x|≤ηX, |y|≤ηY is O(η²XY/R)=O(√Δ). Indeed both coordinates must be nonzero (axis vectors begin at R), and must have the same 2-adic valuation j. There are O(η²XY/4^j) such pairs, and each is accepted by a fraction 2^(j+1)/R of the odd slopes. Sum in j. This is a first moment over slopes, not an assertion that modular inverses mix pointwise.

For every remaining slope the scaled lattice has a basis with diameter O(Δ^(1/4)). To see this directly, take a shortest Euclidean vector u, which is primitive, complete it to a basis (u,v), and subtract a multiple of u from v so the parallel component of v is ≤|u|/2. Its perpendicular component is Δ/|u|. Since |v|≥|u|, this also gives |u|=O(√Δ). The lower bound |u|≥η thus controls both basis vectors. In the congruence lattice, odd pairs form one coset of the index-two kernel of y mod 2, with cell area 2Δ in scaled coordinates and with basis diameter still O(Δ^(1/4)): keep the even basis element and double the odd one, first subtracting one from the other if both are odd.

First ignore coprimality. Tile the scaled box by these cells. Boundary cells lie in an O(Δ^(1/4))-neighborhood of its boundary, and on interior cells the rescaled harmonic weight 1/(s t) on [1,2]² changes by O(Δ^(1/4)). It follows that the weighted mass at each good r is

    (log 2)²/(2R) · (1+O(Δ^(1/4))).

The total over all r is (log 2)²/4+o(1) by elementary odd harmonic sums, since every odd pair has one slope. Therefore the bad r carry o(1) total mass too, even though there is no pointwise estimate there. This proves the l¹ claim before coprimality.

For an odd common divisor d fixed, write (x,y)=d(x',y'). The slope does not change, the harmonic weight is divided by d², and the same argument applies with X/d,Y/d and covolume d²Δ, with the same o(1) conclusion. Use Möbius up to a fixed K. The l¹ error for larger d is O(Σ_(d>K)1/d²), uniformly, by counting pairs of multiples of d in each box and using 1/(xy)≤1/(XY); there are none for d≥2 min(X,Y). Let K grow after Q. The mass tends uniformly to (log 2)²∏_(p odd)(1−p^(−2))/4. This proves the lemma.

**When one side is longer than R Q^ε:** For each fixed d in the same truncated Möbius sum, hold the shorter odd coordinate fixed. For each odd slope, the longer odd coordinate belongs to one residue class mod R. Summing 1/y (or 1/x) over that class differs from (log 2)/R by O(d/max(X,Y)), uniformly in the class, by monotonicity and subdivision into intervals of length R. Summing discrepancies over the R/2 odds gives o(1). The same Möbius-tail estimate completes this case.

## From boxes to corners

Use [Hadamard's slope reduction](hadamard_gaussian_slope_entropy_profile_20261211.md) and the [joint log-triangle and additive-share law](heraclitus_dyadic_rail_corner_joint_log_scale_and_share_law_20261211.md). Discard ac≤Q, a vanishing corner fraction, and work with finitely many dyadic gcds g=2^j, with tail sent to zero at the end. Write u=gx,v=gy; then x,y are odd and coprime. For 0<γ<1, reduction of the actual slope mod R equals x/y mod R at every fixed g for all sufficiently large Q. For fixed g and any fixed share interval I, the number of large corners over (x,y) is |I| Q/(2gxy)+O_g(1). This uses the odd lattice progression on ax+cy=Q/g; removing ac≤Q deletes only O_g(1) progression points. On boxes separated from log(xy)/log Q=1, the total approximation error is o(Q log² Q).

Consider the region log(xy)/log Q ≥ γ+ε. Remove arbitrarily thin fixed-width strips along the axes, along log(xy)/log Q=1, and where either log coordinate is close to γ. The log-triangle law bounds the discarded fraction by the area of these strips, tending to zero with their width. The remaining region can be covered by dyadic boxes, discarding boundary boxes of vanishing mass (the normalized log diameter of a box is O(1/log Q)). Every remaining box satisfies one of the two cases of the mixing lemma with a positive exponent independent of Q: either both sides are below R or one exceeds R by a power of Q, and the product exceeds R by a power of Q. Summing the uniform l¹ errors over O(log² Q) boxes, with corner weight prefactor Q/(2g) and total normalization ≍Q log² Q, gives uniformity of this subprobability. The same argument handles interval restrictions on log coordinates and the share; changing the dyadic layer cutoff and strip widths after Q causes arbitrarily small errors. The limit of the upper portion's mass is 1−(γ+ε)² when γ+ε<1. This gives limsup TV ≤(γ+ε)².

The number of positive pairs with xy≤Q^(γ−ε) is O(Q^(γ−ε) log Q). Their residue support has uniform mass o(1); the log-triangle law gives corner mass (γ−ε)² there after letting the finite layer cutoff grow. This is the opposite TV bound. Send ε to zero. For γ=0 or 1, compare to any neighboring fixed linear resolution using monotonicity of TV under projection.

This pairs with [Hardy's near-Fermat census](hardy_dyadic_outer_band_slope_entropy_and_tv_20261211.md): the one-dimensional harmonic band has TV limit γ, while the full two-dimensional triangle has γ².

Thus the joint product, not the larger coordinate, decides which macroscopic log region mixes. Equivalently the optimal equal-prior test between a rail slope and a uniform odd residue succeeds with limiting probability (1+γ²)/2. The proof does not quantify the transition window where xy and R differ only by subpolynomial factors, or a distribution conditioned on prime or integer quotients.

Archive connection: the [sidecar for dyadic Moore half-rails](absolute_dyadic_completion_moore_half_rails_20261209.md) distinguishes a finite address from the information discarded by its projection. The preserved coordinate here is the residue of x/y; the discarded denominator/numerator sizes decide whether the remaining residue can be recognized. The extra ingredient is the ordinary real area of a two-dimensional congruence-lattice box rather than separate equidistribution in either input.

## Harmonic-model check (not a substitute for the limit proof)

For the g=1 harmonic surrogate, enumerate odd coprime xy≤Q/4 with weight 1/(xy). At h=9,12,15,18,21 and k=floor(h/2), the TV of the part xy≥2R, conditioned on that part, is approximately 0.03075, 0.02692, 0.01566, 0.01567, 0.01096. The full weighted histograms at these sizes still have noticeable finite-size bias; this is not a numerical claim at the critical scale. Execute as the body of a nullary JavaScript function:

```js
let out=[];
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const h of [9,12,15,18,21]){
 const Q=2**h,k=Math.floor(h/2),R=2**k,N=R/2;
 let a=new Float64Array(N),b=new Float64Array(N),all=new Float64Array(N),m=0,bulk=0,low=0,tot=0;
 let iv=new Int32Array(R);for(let r=1;r<R;r+=2)iv[r]=Number((()=>{let x=1n,y=BigInt(r),M=BigInt(R);for(let i=0;i<Math.ceil(Math.log2(k))+1;i++)x=(x*(2n-y*x))&(M-1n);return x})());
 for(let x=1;x<=Q/4;x+=2)for(let y=1;x*y<=Q/4;y+=2){
  if(gcd(x,y)!==1)continue;let w=1/(x*y),i=(((x*iv[y%R])%R)-1)/2;all[i]+=w;tot+=w;
  if(x*y<=R/2){a[i]+=w;low+=w;}
  if(x*y>=2*R){b[i]+=w;bulk+=w;}
 }
 const tv=(v,s)=>s?Array.from(v).reduce((a,z)=>a+Math.abs(z/s-1/N),0)/2:null;
 out.push([h,k,low/tot,bulk/tot,tv(all,tot),tv(b,bulk)]);
}
return out;
```

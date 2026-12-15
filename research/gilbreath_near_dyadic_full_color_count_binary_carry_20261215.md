# Near-dyadic overflow colors follow binary carries

**Exact in the nonnegative integer pinned-wall model.** Let k be odd, E≥2 even, k≥2E+10, and let M=2^k−(k+E). At the first possibly ambiguous column, the count of admissible first-column colors is determined by the binary digit sum. Set

    z = E/2,     B_n = 4n − popcount(n),     n = max{j : B_j ≤ z}.

The count is **6** at z=B_n, **8** at z=B_n+1 or B_n+2, and **4** elsewhere. In particular E=2,4,6,8,10,12,14 gives 8,8,6,8,8,4,6 in this band. This extends [the first nonmonotone plateau](https://github.com/eliottcassidy2000/math/blob/4cadb6f385cb73f65711120cf51e24840909e8ec/research/gilbreath_near_dyadic_eight_six_color_plateau_20261215.md), and converts [the reflected double-inner spectrum](https://github.com/eliottcassidy2000/math/blob/d5f2a6c1f9cd05b895320c3d6ebf739bd03b6907/research/gilbreath_double_inner_color_edge_excess_reflection_20261215.md) into a complete color count in this regime. It does not show which colors consecutive primes realize or certify the next wall.

## The eight candidate colors

The two parents A,B are in column k+1, with maximum 2^(k+1), B=2M and A≥B. Put r=k+E. A half-defect is half the shortfall from that maximum. Index the paired first-column leaves 0 to k+1. The positive weights in the [first-column Pascal defect identity](https://github.com/eliottcassidy2000/math/blob/b2c6bc1cbafab8067625f03e6c3e7ab985c5db0f/research/gilbreath_pascal_first_column_defect_sharp_five_colors_20261215.md) force the zero flags to lie at 0,1,k,k+1 because r<binom(k,2). Call those flags a,b,c,d. The minimum half-defects are a+kb+c and b+kc+d. They are at most r, and the latter must be congruent to r mod 2: every upper minus adds the even subtracted height times its Pascal multiplicity to half-defect. For the stated range, a is free and the surviving triples (b,c,d) are (0,0,1), (1,0,0), (0,1,0), (1,1,1). The first two cases are always realizable: use plus except on the right exterior of B, and before the last row it sees a maximal fixed parent. The edge half-defect u changes by u→u or u→2^(j−1)−u at column j. Starting at d it reaches every integer of parity d up to 2^(k−1) in column k. Choose r−b and use plus on the last row; the isolated B leaf b has weight one there. The same construction keeps A all-plus.

## The new restriction: the left edge of B cannot spend

Consider c=1, so b=d, and the additional B half-defect budget is E−2b≤E. In any ancestor of B in column j−1, the initial leaf zeros cost at most j in half-defect (first and last each at most one, penultimate at most j−2); inherited higher corrections cost at most E by positivity. Its height is therefore at least 2^(j−1)−2j−2E. In particular at any level j≥E+6 a nonzero subtraction costs more than E. At a lower level j≤E+5 the multiplicity of a strictly interior gate in B is at least k+1−j>E, so that gate cannot pay even one positive charge. Zero-cost minuses equal plus numerically.

The only remaining paths are the two exterior edges of B at levels j≤E+5. At these levels the left edge cannot see the last or penultimate zeros, nor a nonzero correction on the far right. If b=1 the left edge stays strictly smaller than the maximal neighboring parent and cannot subtract it. If b=0, the first nonzero minus there would subtract a maximal parent of height 2^(j−1). That same gate is one place inside A's left edge, so its contribution to the half-defect of A would be 2^(j−1)(k+1−j)≥2(k−1)>r, even before any other A charges. The lower bound follows by monotonicity of this expression on 2≤j≤E+5≤k/2. This rules out the left edge even in the single-inner color, where B's parity constraint by itself would allow it.

## The right edge and the binary census

With the penultimate zero present, define u as the right-edge half-defect minus the penultimate leaf's first-column contribution j−1 at column j. It begins at u₂=d, and at low levels j≥3 one can keep u or reflect it to L_j−u, with L_j=2^(j−1)−2j+4. The fixed left parent on this edge has defect exactly two, which gives those two formulas; the subtraction is nonnegative because the right parent's defect is at least two. After the low levels use plus. The final half-defect of B is k+b+u, so the required excess state is E−b. All right-edge charges used in this construction are outside A, and its all-plus value satisfies the A bound.

For each parity, the possible u at column 4 are {0,2,4} or {1,3}. Each stage thereafter is symmetric under reflection around L_j/2. Hence one step after column 4 appends an identical translate, not just an abstract reversed set. The translation from stage j−1 to j is L_j−L_(j−1)=2^(j−2)−2, for j≥5. As j ranges this is exactly the contribution of independent binary digits to

    A_n = 8n − 2 popcount(n).

Thus the even spectrum is A_n+{0,2,4} and the odd spectrum is A_n+{1,3}. No possible target ≤E needs a late step: the smallest new value at stage j is at least L_j−L_(j−1), which exceeds E for j>E+5. Therefore these infinite spectra are exact for the low paths at the stated k, not just necessary conditions. (The two parental cones give a genuine ambiguity: at the terminal inverse corner take A−B or A+B, whose difference is 4M. All other entries can be filled with plus in the pinned nonnegative model.)

For a single inner zero we need E in the even spectrum; for two inner zeros we need E−1 in the odd spectrum. The latter is equivalent to E=A_n+2 or A_n+4, and implies the former. Both cases admit both choices of a. This yields the stated 4/6/8 rule. In particular the two thresholds at E=6 and E=12 really distinguish arithmetic support even though the crude Pascal and mod-2 screen accepts all eight.

If n ends in t ones, B_(n+1)−B_n=3+t, so after the three positions (6,8,8) there are exactly t positions with four colors. From B_n=4n+O(log(n+2)), the eight-, six-, and four-color cases have respective densities 1/2, 1/4, 1/4 among z with k chosen sufficiently large for each z, and O(log(2+X)) counting discrepancies through z=X. This is an exact dyadic carry mechanism in model-parameter space, not a prime-window density. It gives a pointwise version of [the reflected-word discrepancy bound](https://github.com/eliottcassidy2000/math/blob/d7008f239ffff80faf2616f354b180b31f8c1e70/research/gilbreath-reflected-edge-spectrum-discrepancy-linear-log.md). The older [odd-phase/owner atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-triangles-odd-phase-colors.md) is the appropriate comparison: a local admissible height spends different amounts in the two overlapping owners, so checking B alone loses the decisive A constraint.

## Replay

BigInt construction checks all 480 parity/weight-allowed cases for E=2,4,…,120 at k=2E+11, and produces 398 valid joint parental cones. The obstruction for unconstructed cases is the proof above; the numerical check constructs all admitted cases and verifies the two exact parental heights.

~~~js
const bitcount=n=>{let s=0;for(;n;n=Math.floor(n/2))s+=n%2;return s;};
const start=n=>4*n-bitcount(n);
const owner=u=>{let n=0;while(start(n+1)<=u)n++;return n;};
function edgePath(target,d,J,penultimate){
  const max=j=>penultimate?2**(j-1)-2*j+4:2**(j-1);
  const begin=penultimate?2:1;const S=[new Set([d])];
  for(let j=begin+1;j<=J;j++){
    const old=S.at(-1), curr=new Set(old);
    for(const u of old)curr.add(max(j)-u);
    S.push(curr);
  }
  if(!S.at(-1).has(target))return null;
  const minus=new Set();
  for(let j=J;j>begin;j--){
    const old=S[j-begin-1];
    if(!old.has(target)){minus.add(j);target=max(j)-target;}
  }
  if(target!==d)throw Error('reverse');
  return minus;
}
let trials=0,checks=0;
for(let E=2;E<=120;E+=2){
 const k=2*E+11,r=k+E;
 const bN=owner(E/2),offset=E/2-start(bN);
 let count=0;
 for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++)for(let d=0;d<2;d++){
   if(b+k*c+d>r||a+k*b+c>r||(b+k*c+d-r)%2)continue;
   trials++;
   // Stop once the reflected intervals added at future levels have minimum > r.
   let J=5;while(2**(J-1)-2<r)J++;
   const minus=edgePath(c?E-b:r-b,d,J,Boolean(c));
   const permitted=!c||(b?offset===1||offset===2:offset<=2);
   if(Boolean(minus)!==permitted)throw Error('formula');
   if(!permitted)continue;
   let row=Array(k+2).fill(2n);
   if(a)row[0]=0n;if(b)row[1]=0n;if(c)row[k]=0n;if(d)row[k+1]=0n;
   for(let j=2;j<=k+1;j++)row=row.slice(1).map((v,i)=>{
     const value=minus.has(j)&&i===row.length-2?row[i]-v:row[i]+v;
     if(value<0n)throw Error('negative');return value;
   });
   const [A,B]=row, cap=1n<<BigInt(k+1);
   if(A<B||B!==cap-2n*BigInt(r))throw Error('parent');
   checks++;count++;
 }
 if(count!==(offset===1||offset===2?8:offset===0?6:4))throw Error('count');
}
console.log({trials,checks});
~~~

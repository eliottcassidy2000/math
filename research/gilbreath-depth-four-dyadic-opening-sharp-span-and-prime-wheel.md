# Exact gap cost and wheel of the translated depth-four dyadic stencil

For an increasing integer tape with L≥4 positive gaps, suppose the first four folds are strict. Ask that **every** depth-four window have coefficient vector ±(1,0,−2,0,1), the doubled second-difference stencil. Set m=⌊L/2⌋. The exact minimum total gap and minimum largest gap are, respectively,

    L(L+1)/2 + m(m−1)/2,      L + m−1.

The same tapes attain both bounds. This sharpens the distinct-gap bound for the opening of the [simultaneous dyadic lift](https://github.com/eliottcassidy2000/math/blob/bba23ec0e5b0d04b8a8681889213b2b550c9712b/research/gilbreath-two-tape-simultaneous-dyadic-chamber-lift.md). It prices the *stencil*, not one sufficient choice of signs. It says nothing about strictness at depth five or beyond. Indeed the minimizers have constant depth-four row.

## The stencil forces the opening signs

Write g for the gap row and B=|Δg| for row two, where Δ is forward difference. The local coefficient vector on the four gaps must be ±(−1,−1,1,1), by taking negative proper prefix sums of the stencil (the first fold is increasing). The signed coefficients in the next inverse step have magnitudes (1,2,1), and must sum to zero since they act on row two at depth two. Their signs thus alternate. Equivalently the signs of Δg alternate across the three sites of every window. In the last two folds the coefficient vector on B is then ±(1,−2,1), which requires the two neighboring differences of B to have the same sign. Overlaps force Δg to alternate globally and B to be globally strictly monotone. Finally the consecutive values of C=|ΔB| must be different, for depth four to be strict. Conversely these three properties give the desired stencil in every window: with J_i=(−1)^i, up to the constant signs in the first three folds the depth-four operator is |Δ²JΔ²x|=|(E²−1)²x|, using Δ=E−1 and EJ=−JE.

There is no positive integer half-line satisfying the stencil throughout. If B decreases it eventually reaches zero. If B increases, one parity of g decreases by at least one at every step along that parity, and also eventually reaches zero. This uses the inversion above rather than assuming the signs of a particular construction. Compare the [higher-fold chamber obstruction](https://github.com/eliottcassidy2000/math/blob/b8b7b8ed92b477d2a8620cacc40b0f5577825ec1/research/gilbreath-alternating-integer-chamber-obstruction-and-prime-census.md).

## Sorting the two gap tracks gives a weighted path cover

By reversing the order of the gaps if necessary, assume B is increasing. One parity of g strictly decreases (the lower track) and the other strictly increases (the upper track). Every lower gap is smaller than every upper gap, since the maximum lower and minimum upper are the first pair of gaps. In the sorted g list, the successive differences within either track are its corresponding entries C_i=B_(i+1)−B_i. The separator between tracks is B_0. Every choice of positive B_0 and C with C_i≠C_(i+1) is realized: start the sorted list at 1, build the two tracks by those differences, then interleave as above.

If the sorted gap list starts at 1 and has all differences 1, its sum is L(L+1)/2, and its maximum is L. Relative to these baselines, C_i−1 contributes once to the maximum and contributes a weight times C_i−1 to the sum. The weights on the upper track are 1,…,u−1 for upper-track length u. Every lower-track weight is ≥u+1. The separator has weight u and may be set to 1. The indices where C_i>1 must meet every edge of the adjacent-index path on L−2 vertices.

The minimum cardinality of such a cover is m−1. For the weighted bound, match the m−1 upper-track sites of weights 1 through m−1 to distinct adjacent lower-track sites. If upper has m sites this matches all its within-track differences; if it has m+1 sites (odd L, upper first), it skips the first upper difference and matches every other upper difference to the lower difference immediately before it. On each of these disjoint edges the lesser possible contribution is its upper weight. This gives the claimed triangle m(m−1)/2.

For equality every paired upper site has C_i=2 and every paired lower site has C_i=1, since the lower weights are strictly greater. All unpaired sites have C_i=1. In the odd upper-first case the skipped *first* upper site cannot have C_i=1 because its next (lower) neighbor also has 1. Thus equality is impossible in that phase. Otherwise choose C_i=2 on upper differences and 1 on lower differences. This meets all edges and attains both bounds, with sorted minimum and separator equal to 1.

Concretely, writing a=⌈L/2⌉, the lower-first extremizer is

    g_(2j)   = a−j,
    g_(2j+1) = a+1+2j.

For even L there is also the upper-first extremizer given by swapping each adjacent pair. These and their reversals are all the total-span minimizers. For L=6 the lower-first sequence is (3,4,2,6,1,8), of total 24 and maximum 8.

## What survives the prime wheel

Use g as **half-gaps** on odd primes, so the full span lower bound is L(L+1)+m(m−1). For a minimum-span lower-first tape, the half-offsets before the even and odd sites are respectively Q(j) and Q(j−1)+3a, where Q(j)=j(2a+1)+j(j−1)/2. Doubling the offsets does not affect coverage at odd primes.

* At 3 the two images lie in the same translated quadratic-value set, so they omit a residue.
* At 5 the two complete quadratic-value sets cover the field exactly when 3a≡±1 mod 5, i.e. a≡2 or 3 mod 5. For L≥9 both lanes already include five arguments, so this obstructs every prime placement with starting prime >5.
* At any prime p≥7 the two complete images cannot cover the field. A nonzero shift intersects the original quadratic-value set in at least ⌈(p−1)/4⌉≥2 points: a difference of squares equal to a nonzero constant has p−1 ordered roots, at most four per intersection value after completing the square. A zero shift has the same image. Thus larger odd primes add no wheel veto on the lower-first extremizer.
* In the even upper-first extremizer the two half-offset images are Q(j) and Q(j+2)−3a−2. At 3 the shift equals 1 and the two images cover all residues as soon as each lane has three arguments. Hence it cannot be placed on primes >3 for L≥5.

Reversal preserves these coverage tests. In particular for L≥9 with a≡2 or 3 mod 5 a consecutive-prime tape starting above 5 needs at least **two more** units of full span than the integer lower bound. Passing all the wheel tests at other lengths only makes the endpoint pattern admissible: it does not produce consecutive primes or address the leading one at prime 2. This is a wheel on the *sharp span extremizers*, not a wheel on independent parity-track shifts as in [the seam decoder](https://github.com/eliottcassidy2000/math/blob/152f9363421c804ec39589adece076fa5edee763/research/gilbreath-adjacent-krawtchouk-charts-seam-and-sharp-prime-wheel.md).

## Exact replay

The scan below verifies 98,292 sorted-track instances with C_i≤3, including every equality case in this box, at lengths 4 through 16. The matching and structural proofs above have no finite cutoffs.

```js

const abs=x=>Math.abs(x);
function D(a){return a.slice(1).map((u,i)=>abs(u-a[i]));}
function liftRep(g){
 let x=[0];for(const v of g)x.push(x.at(-1)+v);
 let a=x,w=x.map((_,i)=>x.map((_,j)=>+(i===j)));
 for(let r=0;r<4;r++){
  const d=a.slice(1).map((z,i)=>z-a[i]),s=d.map(Math.sign);
  if(s.includes(0))return false;
  w=w.slice(1).map((u,i)=>u.map((z,j)=>s[i]*(z-w[i][j])));
  a=d.map(abs);
 }
 return w.every((u,i)=>u.every((v,j)=>v===u[i]*([1,0,-2,0,1][j-i]??0)));
}
function construct(L,phase,seam,C){
 const low=Math.floor((L+1-phase)/2), out=Array(L);
 let pos=1;
 for(let j=low-1;j>=0;j--){
   out[2*j+phase]=pos;
   if(j)pos+=C[2*(j-1)+phase];
 }
 pos+=seam;
 for(let j=0;2*j+1-phase<L;j++){
   out[2*j+1-phase]=pos;
   if(2*j+3-phase<L)pos+=C[2*j+1-phase];
 }
 return out;
}
let cases=0;
for(let L=4;L<=16;L++){
 const m=L>>1,want=L*(L+1)/2+m*(m-1)/2,cap=L+m-1;
 for(let p=0;p<2;p++){
  function go(C){
   if(C.length<L-2){for(let c=1;c<=3;c++)if(c!==C.at(-1))go([...C,c]);return;}
   const g=construct(L,p,1,C);
   if(!liftRep(g))throw Error("gate");
   const sum=g.reduce((a,b)=>a+b,0);
   if(sum<want||Math.max(...g)<cap)throw Error("below bound");
   const eq=C.every((u,i)=>u===1+(i%2!==p));
   if((sum===want)!==(eq&&(p===0||L%2===0)))throw Error("equality");
   cases++;
  }
  go([]);
 }
}
if(cases!==98292)throw Error('count');
console.log(construct(6,0,1,[1,2,1,2]));

```

# Forty entries are necessary and sufficient to hide four reset coefficients on one rational progression

For two distinct equal-size histograms with widths in a single rational geometric progression, the least size for agreement on (C,J₁,J₂,J₃) is **40 on each side**. The progression and its occupied exponents are unrestricted. This extends the [three-coefficient minimum of 18](https://github.com/eliottcassidy2000/math/blob/f6683ac06a0d0a739be2c49feaf5f5102e6217ac/research/cauchy-gilbreath-geometric-reset-collision-with-many-widths.md). This is an abstract histogram theorem, not a realization by legal hub tapes or actual prime gaps.

## Reduction and witness

The [all-orders reset expansion](https://github.com/eliottcassidy2000/math/blob/a5a75de1d8f5c02dff20dce533260197db0cb21d/research/gilbreath-finite-prefix-reset-all-log-orders-stieltjes.md) reduces the four equalities to equality of the reciprocal-width-weighted log moments of degrees 0 through 3. Cancel all equal counts at the same width and write the widths as D(A/B)^i, with coprime A>B>0. Set P(X)=sum c_i X^i, where c_i are the signed multiplicities. The separate sample-size equation is P(1)=0. The moment equations say that B/A is a root of multiplicity at least four: translate away log D and use the change of basis from i^k to falling factorials. The primitive polynomial (AX−B)^4 divides P over the integers by Gauss's lemma. Thus A^4 divides the last nonzero count and A^4 is at most the one-sided mass. Up to mass 40 only A=2, B=1 is possible.

For widths D·2^i, here are the nonzero counts of the witness:
- Positive (exponent:count): 0:1, 2:10, 3:1, 6:6, 7:6, 9:8, 10:8.
- Negative: 1:6, 4:8, 5:9, 8:1, 12:16.

The coefficient of u^4 in P(1/2+u) is 166656/4096 = 651/16, so the fifth coefficient separates this pair. Nothing is assumed about widths beyond the one progression; in particular the previous [two-radix 13-entry collision](https://github.com/eliottcassidy2000/math/blob/dd9fe53de350a655270ddb1e2402c03a472c7225/research/gilbreath-three-coefficient-thirteen-entry-histogram-collision.md) is on a different carrier.

## Finite proof with no exponent cutoff

Feed c_0,c_1,… in that order into the reversed Horner polynomial at 2+u, truncated modulo u^4. Start by choosing the overall sign so that c_0>0 (translate the least occupied exponent to zero). A state consists of four integer coefficient registers h_i and the used positive and negative masses p,n. Appending a coefficient d replaces h by (2+u)h+d and charges d to the appropriate mass.

If the current prefix can be completed with digits d_j, its register is minus sum over j≥1 of d_j(2+u)^(-j) in the same ring. For register i, the tail weights all have sign (−1)^i and magnitude binom(j+i−1,i)/2^(j+i). Adjacent ratios are (j+i)/(2j), so the four maximum weights are 1/2, 1/4, 3/16, 5/32. If (−1)^i h_i is positive, only the unspent negative budget can account for its magnitude, and vice versa. This bounds the full state graph independently of the number of skipped powers. A completion has balanced masses and zero registers; memoization loses no possibilities. A zero step at a zero register does not change the state and may be dropped. The replay below visits 28,690 nonterminal states at 39 without a completion; at 40 it visits 35,437 and finds the displayed witness. The cap at 39 excludes every smaller cap, not just positive mass exactly 39.

~~~js
function game(r,M){
 let seen=new Set(), hits=[];
 const max=[ [1,2],[1,4],[3,16],[5,32] ];
 function go(h,p,n,path){
   if(h.every(x=>!x)&&p===n){hits.push(path);return;}
   if(h.some((x,j)=>Math.abs(x)*max[j][1]>max[j][0]*(x*(j%2?-1:1)>0?M-n:M-p)))return;
   const key=[p,n,...h].join();if(seen.has(key))return;seen.add(key);
   let t=h.map((x,j)=>2*x+(j?h[j-1]:0)),u=t[0];
   for(let d=Math.max(n-M,-Math.floor((M-p)/2)-u);d<=Math.min(M-p,Math.floor((M-n)/2)-u);d++){
    if(!d&&h.every(x=>!x))continue;
    t[0]=u+d;go(t,p+Math.max(0,d),n+Math.max(0,-d),[...path,d]);
   }
 }
 for(let d=1;d<=M;d++)go([d,...Array(r-1).fill(0)],d,0,[d]);
 return [seen.size,hits];
}
const [n39,w39]=game(4,39),[n40,w40]=game(4,40);
const p=[1,-6,10,1,-8,-9,6,6,-1,8,8,0,-16];
if(n39!==28690 || w39.length || n40!==35437 ||
   !w40.some(q=>String(q)===String(p))) throw Error("state graph");
function moment(k){
  let s=0;
  for(let i=k;i<p.length;i++){
    let b=1;
    for(let j=1;j<=k;j++) b=b*(i-j+1)/j;
    s+=p[i]*b*2**(12-i+k);
  }
  return s;
}
if(p.reduce((s,x)=>s+x,0)!==0 ||
   p.reduce((s,x)=>s+Math.max(0,x),0)!==40 ||
   String([0,1,2,3,4].map(moment))!=="0,0,0,0,166656") throw Error("witness");
~~~

## An all-orders upper bound with base below 2.41

Let M_r be the minimum one-sided mass hiding r consecutive reset coefficients starting at C. The rational-root argument gives M_r≥2^r. The naive signed binomial (1−X)(1−2X)^r has mass 3^r. A smaller exponential construction takes
P=(1−X)(1−2X)^s F(X)^q, where r=5q+s, 0≤s<5, and
F=(1−2X)^5(1+X)(1+X+X²).
The extra factors do not vanish at 1/2, so the next coefficient always separates it. For |z|=1 put x=|1+z|² in [0,4]. Then |F(z)|²=(9−2x)^5 x(x−1)². Its only possible nontrivial interior maxima are at (39±sqrt(945))/32, since the derivative's sign is that of (x−1)(−16x²+39x−9) there. The endpoint values are 0 and 36. Bracket the two critical points by [2580,2582]/10000 and [21793,21795]/10000 and bound the three nonnegative factors independently at the appropriate endpoints: both upper bounds are <(241/100)^10. Parseval and Cauchy–Schwarz now bound the coefficient l1 norm by sqrt(deg P+1) times the unit-circle maximum. In particular M_r=O(sqrt(r+1)·2.41^r); optimal exponential rate not asserted.

This is the polynomial-vanishing move from the [archive's Armstrong/Prouhet wheel](https://github.com/eliottcassidy2000/math/commit/39d7ecfa336e945fa372f45ccd0ebd03d1857085) and the [classical Prouhet–Tarry–Escott formulation](https://www.math.ucla.edu/~pak/hidden/Courses/Borwein-TEP.pdf), with two marked changes: multiplicity is at the reciprocal progression ratio rather than at 1, and equality of sample sizes is a separate simple root. More moment reads improve finite identification at fixed sample budget, but these collisions explain why a fixed list of aggregate reads does not supply individual tape labels or the leading Gilbreath boundary.

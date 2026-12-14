# Exact singleton-star optimum when the median halves first overlap

Continue [Weil’s separated median theorem](https://github.com/eliottcassidy2000/math/blob/8b7c4773787b062b67b5f2e26b9a0bc56d827fa4/research/weil_mixed_prime_separated_star_median_parity_20261214.md) and [Neményi’s touching case](https://github.com/eliottcassidy2000/math/blob/b682f2da57ff9000f3b6628da545f221f472e1d3/research/mixed_prime_separated_star_exact_parity_plateau_20261214.md). This result is within the equal-signed singleton-star family, not the all-trade minimum, and not a result about Erdős #600.

Sort the s≥5 sheet primes. Write k=s−3, A=sum of the k lower primes, h and g for the third- and second-largest sheets, S for the total, D=2^(s−1), and T=sum_{i≤k} 2^(i−1)p_i. Assume **1≤d=A−h≤p₁**. Let e=(A−g)₊ and m=A−e. The exact unrestricted median interval of this family is **[m,A]** and its normalized cost is

    F = S − A/2 + (T + 2d + e)/D.

If p₁+e is odd, every integer center in [m,A], and only those, is a cheapest full-denominator star. If p₁+e is even, the unique cheapest such center is **m−1**, and its cost is **F+1/D**.

In contrast to the separated case, the prime 2 is not necessary for the median to lose the full denominator. For {7,11,13,17,19}, A=18, d=5 and e=1. Both unconstrained centers 17 and 18 lose the denominator, and the unique full-denominator optimum is center 16 at 60+9/16.

## Proof

Use C(c)=S+c−L(c)/D, L(c)=sum_I min(c,R(I)), and R(I)=sum of I minus its largest element, with R(empty)=0. Full denominator is odd L(c) (see the [weighted-star formula](https://github.com/eliottcassidy2000/math/blob/8f8e56e06c1d64a9df31213b43573a6fcbbd219d/research/mixed_prime_three_cube_optimum_and_four_cube_full_denominator_20261214.md)). The change in cost from c to c+1 is (#{I:R(I)≤c}−D)/D.

Divide subsets by whether they contain at most one top-three sheet (low half) or at least two (high half). Each half has D entries. In the low half exactly three entries equal A (all lower primes and one of three top sheets); the other entries are at most A−p₁≤h. In the high half the only entries strictly below A are h twice, and g once if g<A. Indeed, adding any lower prime to a two-top-sheet subset adds at least p₁, and a three-top-sheet subset contributes at least h+g>A. Counting these residuals, the CDF is D−1 from h through m−1 and D on the integer interval [m,A−1] (empty when m=A). At A it jumps to at least D+2. There is no earlier minimizing center by monotonicity. Consequently [m,A] is the exact median interval.

At c=A the low-half loss is its full sum, equal to D A/2−T by Weil’s identity. The high-half loss is D A−2d−e. This gives F. The parity of L(A) is p₁+e modulo two since D A and D A/2 are even, and T is congruent to p₁. On a flat interval each loss step is D, so the entire interval has this parity. If forbidden, the immediately preceding center m−1 pays 1/D and differs in loss by D+1, hence is eligible. To its left the cost increases strictly, while the first step right of A costs at least 2/D, and all subsequent steps cost at least as much. This proves uniqueness.

The [span-pivot atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md) is the relevant principle: retain two multiset blocks and their multiplicities even when their numerical supports overlap. The [same session’s three archived transfer tests](https://github.com/eliottcassidy2000/math/blob/965d37bb734f2472487d073f35611043c7065b37/research/mixed_prime_two_sheet_first_fraction_all_pairs_20261214.md#archive-transfers-and-finite-check) apply in changed roles: root cancellation motivates removing each subset maximum before taking its order statistic; the dyadic parity clock reads loss parity after the median reduction; the capacity caution keeps this family result separate from the global cycle-trade minimum.

## Independent exact replay

Enumerate all 2–5 element lower sets from primes through 53. For every admissible h from primes through 83, take each succeeding g through A+7 (or the next prime after h if larger), with one further prime in the list as the largest sheet. Replay every feasible positive integer center up to max residual plus one against the formula. The run covered 3,469 banks, including 1,135 with g<A and 640 at d=p₁. Replay kernel:

```javascript
const check = (p)=>{const s=p.length,k=s-3,A=p.slice(0,k).reduce((a,b)=>a+b,0),h=p[k],d=A-h,g=p[k+1],D=2**(s-1),S=p.reduce((a,b)=>a+b,0),T=p.slice(0,k).reduce((a,b,i)=>a+b*2**i,0);
if(!(d>=1&&d<=p[0]))return null;
const e=Math.max(A-g,0), m=A-e, odd=(p[0]+e)%2, R=[];
for(let j=0;j<2**s;j++){let sum=0,max=0;p.forEach((x,i)=>{if((j>>i)&1){sum+=x;max=x;}}); R.push(sum-max);}
let best=Infinity,w=[];
for(let c=1;c<=Math.max(...R)+1;c++){let loss=R.reduce((ss,r)=>ss+Math.min(c,r),0);if(loss%2===0)continue;let cost=D*(S+c)-loss;if(cost<best){best=cost;w=[];}if(cost===best)w.push(c);}
let expected=D*(S-A/2)+T+2*d+e+1-odd, centers=odd?Array.from({length:e+1},(_,i)=>m+i):[m-1];if(best!==expected||String(w)!==String(centers))throw Error(JSON.stringify({p,A,d,best,w,expected,centers}));
return{p,A,d,e,c:w,best:best/D};};
const small=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
const P=[...small,59,61,67,71,73,79,83];
let count=0, overlap=0, edge=0;
for(let j=0;j<2**small.length;j++){
  const low=small.filter((_,i)=>(j>>i)&1);
  if(low.length<2||low.length>5) continue;
  const A=low.reduce((a,b)=>a+b,0);
  for(const h of P.filter(x=>x>low.at(-1)&&x<A&&A-x<=low[0])){
    const start=P.indexOf(h)+1;
    for(let t=start;t<P.length-1&&P[t]<=Math.max(A+7,P[start]);t++){
      const result=check([...low,h,P[t],P[t+1]]);
      count++; overlap+=Number(result.e>0); edge+=Number(result.d===low[0]);
    }
  }
}
if(String([count,overlap,edge])!=="3469,1135,640") throw Error("coverage");
```

The next regime starts at d>p₁: high residues from a top pair plus a lower sheet start entering the same median calculation, so the two-deficit formula need not persist.

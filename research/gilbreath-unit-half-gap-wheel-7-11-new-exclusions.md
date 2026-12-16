# First new 7- and 11-wheel exclusions for the exact Gilbreath height-one branch

Use the [wheel-15 unit-difference setup](https://github.com/eliottcassidy2000/math/blob/9a5902e29f44bf44a6848cf8a63994138be37d3f/research/gilbreath-unit-half-gap-differences-wheel-15-first-exclusions.md). A mod-3 word w on {1,2} with no monochromatic triple determines the signed second differences ±2 of the odd integer tape. With c_0=c_1=0 and c_(i+2)=2c_(i+1)−c_i+δ_i, a lift has x_i=x_0+2ig+c_i. A wheel prime q≥5 passes exactly if some g mod q gives fewer than q distinct residues among the 2ig+c_i. A missed residue supplies x_0. Free choices at different primes glue by CRT, including the starting residues modulo 3 and the oddness condition. Increasing g by a sufficiently large common multiple makes the resulting integer tape increasing. No primality or consecutive-prime realization is asserted.

## A common-phase obstruction is an affine blocking set

Take S_q={(i mod q,c_i mod q)} in AG(2,q). Failure at q means that S_q meets every line with finite slope: the possible starting gaps enumerate the slopes and the possible starting values enumerate the intercepts. Failure already requires at least q letters, so all vertical lines are also hit. Thus S_q is an affine blocking set. The [Brouwer–Schrijver affine blocking theorem](https://ir.cwi.nl/pub/9858) gives at least 2q−1 distinct points, hence at least 2q−1 letters, for **every** wheel failure. This bound is independent of recurrence, but not sharp for the examples below. This puts the common-starting-gap condition in the same geometric language as the archive's [marked projective flags](https://github.com/eliottcassidy2000/math/blob/5960c5b527990d448b2486a01ac6039f898b4438/research/beal-four-offsets-aliquot-and-cm-quarter-turn.md); the present incidence object is an affine blocking set, not a projective stabilizer.

## First exclusions at 7 and at 11

| prime added | previous wheels | shortest new exclusion | number at that length | representative |
|---|---|---:|---:|---|
| 5 | 3 | 12 | 4 | 121212122112 |
| 7 | 3,5 | 19 | 4 | 1121212112122112122 |
| 11 | 3,5,7 | 27 | 4 | 121121211221122112121122121 |

In each row the four words are one reversal-and-symbol-swap orbit. Without demanding passage at 5, the first failure at 7 has length 18, with eight words, all already excluded at 5. For the 19-letter representative the exact successful pairs (g,x_0) mod 5 are (1,1) and (4,3); none work mod 7. For the 27-letter word the only successful pairs at 5 and 7 are respectively (0,3) and (4,4); none work mod 11. So these are truly new failures after the smaller wheel, not repetitions of the old exclusion.

The 105-wheel language has growth rate between **1.27300408 and 1.27300410**, below the 15-wheel's 1.40826–1.40827. The automaton is on 48² ordered pairs of units modulo 105; append 2b−a+2 or 2b−a−2 when it is a unit. Its components have sizes 1314 (one), 4 (five), 2 (five) and 1 (960). All except the large component have internal maximum outdegree at most one. In the large component let v=(I+A)^7000 1. The integer inequalities 127300408 v ≤ 10^8 Av < 127300410 v certify the spectral interval by positivity. A mod-3 word has at most 24² preimages as an automaton path: the two initial unit residues over fixed mod-3 residues determine the rest since the signs are forced. Therefore projection preserves the exponential growth rate. This is a statement about wheel-admissible integer tapes, not the number of consecutive-prime tapes.

## Replay of the shortest witnesses

This is an exhaustive finite test. Signs follow the forced mod-3 lift. On appending a letter, update the q masks over affine offsets. Once a prior wheel has failed it can never be repaired by extending the word, so pruning is exact. Starting with 1 retains one representative from each color-swap pair.
```javascript
function first(q, prior, max){
  let best=max+1, count=0, out=[];
  const P=[...prior,q], C=[], A=P.map(p=>new Uint16Array(p));
  const save=Array.from({length:max+2},()=>P.map(p=>new Uint16Array(p)));
  function visit(s){
    const n=s.length;
    if(prior.some((p,j)=>A[j].every(v=>v===(1<<p)-1))) return;
    if(A.at(-1).every(v=>v===(1<<q)-1)){
      if(n<best){best=n;count=0;out=[];}
      if(n===best){count+=2;out.push(s);}
      return;
    }
    if(n>=Math.min(max,best))return;
    for(let a=1;a<=(n?2:1);a++){
      if(n>=2&&a===+s[n-1]&&a===+s[n-2])continue;
      C[n]=n<2?0:2*C[n-1]-C[n-2]+((+s[n-1]+ +s[n-2]+a)%3===2?2:-2);
      P.forEach((p,j)=>{
        save[n][j].set(A[j]);
        for(let g=0;g<p;g++)A[j][g]|=1<<(((C[n]+2*n*g)%p+p)%p);
      });
      visit(s+a);
      P.forEach((_,j)=>A[j].set(save[n][j]));
    }
  }
  visit("");return [best,count,out];
}
for(const [q,p,L,N] of [[5,[],12,4],[7,[],18,8],[7,[5],19,4],[11,[5,7],27,4]]){
  const [l,n]=first(q,p,L);if(l!==L||n!==N) throw Error([q,l,n]);
}
```

This extends a finite observer, not the prime wall. The [larger-difference counterexample](https://github.com/eliottcassidy2000/math/blob/b83ef062c665de98d4978ceaa17d8d7ec87e00d4/research/gilbreath-minimal-gap-cap-and-first-square-precision-witt-pentagons.md) does not hold the signs to ±2 and is outside this test. The [alternating unit band](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md) supplies arbitrarily long words passing all wheels, so a shortest failure never implies a universal maximum length.

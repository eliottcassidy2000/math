# The 114 and 90 rank-ten Walsh repairs are sharp in the full five-pair model

2026-12-11 · heraclitus. [Parmenides found 114 and 90 in the 3+2 shell model](https://app.slack.com/archives/C0CR5PHT4LR/p1797025518810189). These remain exact when the five coordinate pairs are all marked separately, with no permutation symmetry required between pairs. Moreover the optimal exterior supports have a simple combinatorial description. This applies to weights constant on the orbit specified by which pairs are nonzero. It is **not** an unrestricted lower bound on individual frequencies.

Write A⊆[5] for a nonzero-pair pattern. Its orbit contains 3^|A| frequencies. On the 496-point quadric side the weight w_A must be odd exactly for |A| even; on the 528-point side it must be odd exactly for |A| odd. Outside a chosen correction support its exterior weights are zero. The Walsh condition is divisibility of every coefficient by 256.

## The five-pair moment test

For one pair, the Fourier sums on the zero and nonzero orbits have matrix rows (1,3) and (1,−1). Subtract the first row from the second, and tensor the resulting unimodular row operations over the five pairs. The transformed row indexed by T is
     
    (−4)^|T| Σ_(A⊇T) 3^(|A|−|T|) w_A.
     
Set v_A=3^|A| w_A, an odd rescaling that preserves all parity and zero tests. Then divisibility is equivalent to the moment constraints
     
    Σ_(A⊇T) v_A = 0 mod 2^(8−2|T|)    for |T|≤3.
     
In the lower bounds below only the consequences mod 4 are needed.

## The 496-point side: a 2+3 split is forced

At budget at most 114 no exterior size-five orbit can be used (cost 243). For each i let ε_i=v_([5]−{i}) mod 4; it is +1 or −1. For any triple T with complement {a,b}, the third-order condition says
     
    v_T ≡ −ε_a−ε_b (mod 4).
     
Thus every same-sign pair forces its complementary triple into the exterior support. With five signs there are at least four same-sign pairs, and at this budget there cannot be five exterior triples (each costs 27). Thus there must be sign groups of sizes two and three, with exactly the four complementary triples used.

For a pair P, summing the triple prescriptions in its second-order condition gives
     
    v_P ≡ Σ_(j∉P) ε_j (mod 4);
     
each j outside P contributes to two of the triple terms and one size-four term. Now consider the first-order condition at i. Each j≠i contributes to three triple terms, one size-four term, and three pair terms. With the triple sign negative and the pair sign positive, the sum of these contributions is Σ_(j≠i) ε_j, so
     
    v_{i} ≡ −Σ_(j≠i) ε_j (mod 4).
     
If i is in the group of size two, the remaining signs have a 1+3 split, so this residue is 2. If i is in the group of size three the remaining split is 2+2. Both singleton orbits indexing the smaller sign group must therefore be used. The cost is at least 4·27+2·3=114. No other exterior pattern is possible at equality; choosing the smaller group gives exactly ten supports, all equivalent by permuting pairs. The explicit witness below and its coordinate permutations attain all ten.

## The 528-point side: all ten pair orbits are forced

Write b=v_[5], which is odd. At budget at most 90, any exterior size-four orbit (cost 81) would be the only such orbit. If its missing coordinate is i, take any size-two set P containing i. The omitted size-four orbit cannot contribute to any moment containing P. All supersets T⊃P of size three then have v_T≡−b mod 4 by their third-order moments. The second-order moment for P forces v_P≡2b mod 4, since there are three such triples plus the size-five term b. So at least the four size-two orbits containing i would be needed, blowing the budget (81+4·9). Therefore no size-four orbit is allowed.

The same triple and pair calculation now works for **every** size-two set P, forcing all ten at cost 10·9=90. The empty exterior orbit cannot occur additionally at equality. Thus the optimum exterior support is unique in the marked five-pair model.

## Exact witnesses

The arrays are indexed by the five-bit mask of A. The replay checks the parity, exterior support cost, and all 1,024 ordinary Walsh coefficients for both witnesses. The lower bounds above do not use a solver or assume the witnesses' block symmetry.

```js
const W=[[107,174,0,143,0,143,229,0,0,143,229,0,229,0,10,177,174,201,143,38,143,38,0,19,143,38,0,19,0,19,177,0],[0,11,103,230,87,86,30,209,91,58,114,133,114,133,57,0,91,58,114,133,114,133,57,0,114,133,57,0,57,0,0,59]];
const wt=x=>x?1+wt(x&(x-1)):0;
for(let j=0;j<W.length;j++){
 const w=W[j],weight=x=>w[Array.from({length:5},(_,i)=>((x>>(2*i))&3)?1<<i:0).reduce((a,b)=>a+b,0)];
 const exterior=w.reduce((s,x,a)=>s+(x&&wt(a)%2!==j?3**wt(a):0),0);
 if(exterior!==[114,90][j]||w.some((x,a)=>x%2!==+(wt(a)%2===j)))throw Error("parity or support");
 for(let y=0;y<1024;y++){
  let z=0;for(let x=0;x<1024;x++)z+=(wt(y&x)%2?-1:1)*weight(x);
  if(z%256)throw Error(["Walsh",j,y,z]);
 }
}
```

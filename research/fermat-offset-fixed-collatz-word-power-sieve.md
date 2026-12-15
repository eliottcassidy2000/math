# Fixed signed Collatz words admit a uniform Fermat square-table power sieve

This extends the [same-rung translation sieve](https://github.com/eliottcassidy2000/math/blob/77a14e859808118ac28fcdaae26769524704ea93/research/fermat-offset-translated-square-table-correlation-sieve.md) to genuine consecutive steps on a specified signed valuation word. The translation proof used an additive cycle of equal edge lengths. Here the different edge lengths are separated by their **3-adic valuations**.

Fix a finite word (e_j,epsilon_j), with e_j>=1 and epsilon_j in {−1,+1}, and let h_0=x, h_(j+1)=(3h_j+epsilon_j)/2^e_j. Fix any s distinct indices J of the word, including zero if desired. Require the usual input and exact-halving guards where relevant; alternatively ignore them for this upper bound. For one Fermat rung D=M²+1, count integers x in any interval of length H>=2 for which every monitored h_j is an integer and every

    D−(h_j−M)², j in J,

is an integer square. The count is **O_(word,J)(H^(1/2^s))**, uniformly in the rung and interval origin. This is a bound for a marked finite corridor, not a claim about arbitrary Collatz trajectories or a second Fermat orientation.

## Why the full square tests do not collapse

Write E_j=e_0+...+e_(j−1). The affine coefficient in h_j=a_j x+b_j is a_j=3^j/2^E_j. At an odd prime p not dividing 3D, identify the roots of a monitored polynomial with an unordered edge. Orient the edge from the minus-root to the plus-root. Its displacement in the additive closure of F_p is

    2 sqrt(D)/a_j = 2 sqrt(D) · 2^E_j / 3^j.

In any cycle of distinct edges, including two parallel edges, summing along the oriented cycle would give a nonempty signed relation among the reciprocals 1/a_j. None vanishes over Q: among the selected terms, the one with largest j has the unique smallest 3-adic valuation (equal to −j). Multiplying by 3^max(j) gives exactly one summand nonzero modulo 3. Define a fixed exceptional integer as the product of nonzero numerators of all such signed sums. At a prime outside its factors no cycle or repeated edge survives. This proof needs no separation of the individual roots. The offsets b_j can make edges meet; they cannot change their lengths.

Every nonempty subset of edges therefore has a vertex of odd degree, so a nonempty product of the corresponding quadratics is nonsquare. Expanding the square-row indicator and applying the [quadratic Weil bound](https://assets.press.princeton.edu/chapters/i9766.pdf#page=2) gives p/2^s+O_s(sqrt p) admissible starting classes at each remaining prime. Zero rows change the count by O(s). The original exact divisibility guards, if enforced, only remove classes from this necessary test.

## Uniformity and the marked-table bridge

Apply the larger sieve as in the translation paper. The bad primes from the finite word have a fixed total log-weight. The rung-dependent omitted primes divide F_n, and their total sum of log(p)/p is bounded absolutely because ord_p(2)=2^(n+1). Thus the denominator is 2^s log Q − log H + O_(word,J)(1); take Q a sufficiently large word-dependent constant times H^(1/2^s).

For the old signed two-halving table, the source row is 8d+epsilon and the entry is 6d+epsilon, with (3(8d+epsilon)+epsilon)/4=6d+epsilon and inverse address (entry−epsilon)/6=d. Their linear transport is one of the affine steps above; the 1/7 branch mark determines the integer constant and whether the branch is legal. Replacing + by − changes a constant, not the 3-adic order of the slope. The [Bott archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_bott_marked_periodicity_20261007d.md) asked which labels survive stabilization: here the actual exponents j and E_j give a retained arithmetic separator. Forgetting time, or identifying two readings of the same state, loses it. No stable homotopy equivalence is asserted.

The replay checks the signed separator for varied words and monitored subsequences; the 3-adic proof is not finite.

```js
const G=(a,b)=>b?G(b,a%b):a<0?-a:a;
function signedSumNonzero(w,JJ){
 const E=[0];for(const k of w)E.push(E.at(-1)+k);
 const N=Math.max(...JJ);
 const U=JJ.map(j=>2n**BigInt(E[j])*3n**BigInt(N-j));
 let checks=0;
 function go(i,x,used){if(i===U.length){if(used&&x===0n)throw [w,JJ];if(used)checks++;return;}
  for(const z of [-1n,0n,1n])go(i+1,x+z*U[i],used||z!==0n);
 }
 go(0,0n,false);return checks;
}
let checks=0;for(const w of [[2],[2,2,2],[1,1,1,1],[1,4,2,5,3,2],[7,2,4,1,8,3,1,4]]){
 let J=Array.from({length:w.length+1},(_,i)=>i);
 checks+=signedSumNonzero(w,J);
 if(J.length>=4)checks+=signedSumNonzero(w,J.filter(j=>j%2===1));
}
console.log({checks});
```

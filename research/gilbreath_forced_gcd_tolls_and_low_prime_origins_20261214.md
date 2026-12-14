# Gilbreath: forced gcd tolls and the first surviving origin tier

December 14, 2026. Start from [Euler's ordered rise budget](https://github.com/eliottcassidy2000/abstract-structures/blob/d326a42a28101cfa687ecb8b177b8125ced825f2/cards/marked-ray-escape/gilbreath-boundary-residue-rise-budget.md), [fixed-origin parity toll](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-fixed-origin-parity-toll.md), and [the four-zero carry chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md). Parmenides immediately killed the height-two origin using positive gaps; Euclid killed height three using the prime-3 prefix. Weil's unanchored admissible square tail shows why the prefix cannot be discarded.

## 1. The forced toll times on every route

Take any finite input of length d+1. Row t of its full triangular cone is R_t. Write g_t for the nonnegative gcd of its entries (zero for an all-zero row). Choose any path from a top entry to the apex and let v_t be its skipped sibling in R_t. Then
```
g_t = gcd(g_(t+1), v_t).
```
Indeed every entry of R_(t+1) is, up to sign, a difference of two successive entries of R_t. Together with any one entry of R_t, these differences reconstruct all entries by signed prefix sums in both directions. More precisely, on a named sign chamber the map from a row to its vector of signed adjacent differences and its named sibling coordinate is integer unimodular. Iterating gives a unimodular chart whose coordinates are the apex and the d sibling tolls, in any order.

For a positive apex h, all g_t are positive, g_t divides g_(t+1), and g_d=h. If a modulus m divides h but not g_0, the last time at which the skipped sibling is not divisible by m is exactly the last t for which m does not divide g_t. This time is independent of the chosen path: later g_t's divide their siblings, and at the transition the displayed identity forces a nonmultiple. Distinct prime powers can therefore demand tolls at distinct named steps, with no independence assumption. On a larger-parent path from height G, the ordinary budget is G−h=sum(v_t); in particular it must pay at least g_t at every strict gcd jump. If G−h is already needed by separate local tolls, choose compulsory jump times outside those steps before adding, to avoid double counting.

Another form: if for some r the row R_r has gcd 1, any positive apex h≥2 forces a nonzero skipped sibling at or after step r. If h has an m-divisor absent from g_r, the later charge can be required not divisible by m. A zero-charge tail of constant height h forces the entire row at the start of that tail to be divisible by h. This strengthens the Rule 90 parity-only statement, and does not require any behavior of primes beyond the explicitly used anchor.

## 2. The first three small origin tiers cannot reach the actual wall

Normalize the consecutive odd prime gaps by 2, starting at 3. The first three gaps are (1,1,2); the first two entries of row 1 are (0,1), and row 2 begins with 1. Thus every anchored cone of depth d≥2 has g_1=g_2=1 (and the d=2 apex is already 1). The first toll on any larger-parent path costs at least 1 because top gaps are positive. A height-2 or height-3 origin cannot leave a height ≥2 after paying both the first charge and the mandatory later charge from g_1=1.

A height-4 origin is an actual prime gap 8. It cannot have an adjacent gap 2, since both 8 and 2 are 2 mod 3 and three primes above 3 cannot have two consecutive steps of that residue in either order. The first anchored gaps take care of the edge at 3. Hence the first charge is at least 2, and the later one costs at least 1. Height 4 cannot reach orange either.

## 3. Exactly one remaining charge profile at height five

If a height-5 origin reaches an apex h≥2, the first charge must be 1. A first charge of 2 is impossible: prime gaps 10 and 4 are both 1 mod 3. A first charge of at least 3 plus the mandatory later positive charge already overspends. After the first charge, the path is at height 4, above neighboring top gaps of heights 5 and 1. Its next sibling can be zero only if the third top gap repeats either the height-1 or the height-5 gap it touches. Neither repetition is possible above 3, again modulo 3. Consequently the second charge is positive. The anchored g_2=1 forces a third positive charge after them. Thus h=2, all three charges are exactly 1, and the first two are at steps 0 and 1. The third is forced to be at the last odd-containing row of the parity cone. Before that step the route has height 3 and skips zeros; after it it has height 2 and skips zeros.

Up to reflection, the first two steps can use only top triples (4,5,1), (6,5,1), (5,1,2). This is a local necessary list, not a sufficient continuation criterion. To finish tier five, test the zero-charge height-3 bridge from one of these triples to the forced parity row. The height-four exclusion and tier-five reduction are unconditional on actual primes; the full conjecture remains open.

## Replay

This JavaScript checks the gcd identity on all paths in all tapes of lengths two through six over {0,1,2,3}; the count is 727584 individual edges.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let checks=0;
for(let d=1;d<=5;d++)for(let u=0;u<4**(d+1);u++){
  let n=u,R=[[]];
  for(let j=0;j<=d;j++){R[0].push(n%4);n=Math.floor(n/4);}
  for(let t=0;t<d;t++)
    R.push(R[t].slice(1).map((a,x)=>Math.abs(a-R[t][x])));
  let g=R.map(r=>r.reduce(gcd,0));
  for(let mask=0;mask<2**d;mask++){
    let x=0;
    for(let t=d-1;t>=0;t--){
      let k=mask>>t&1;
      if(gcd(g[t+1],R[t][x+1-k])!==g[t])throw Error("gcd");
      x+=k;checks++;
    }
  }
}
if(checks!==727584)throw Error(checks);
```

### Cross-links

The [marked log-cycle elimination](https://github.com/eliottcassidy2000/math/commit/61910b6f746f9340f07495ee7c5e9a3039ba173d) suggests retaining a tree coordinate before integrating; no Schanuel input is used here. The [Newton lattice normalization](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb) suggests factoring out mandatory determinant budgets before trying to save one. [Tournament field/radix tagging](https://github.com/eliottcassidy2000/math/commit/17de71918c94054127340635a40dd78aac56e5e9) suggests combining quotient and named location instead of replacing detailed data by an unmarked scalar. These are methodological connections, not implications for Chan–Pak or absolute shtukas.

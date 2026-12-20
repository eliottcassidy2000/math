# Three-read feedback hidden from all leaf-only data

[Euler's theorem](https://github.com/eliottcassidy2000/math/blob/073efc6cec095ddd6f9076d6489229dadce98312/research/euler-broadcast-three-read-no-feedback.md) excludes three-read feedback gains for symmetric broadcast trees. The conclusion cannot be inferred even from the entire leaf-only law together with every root/two-leaf marginal. This note considers an abstract correlated observation model, not another independent-edge tree.

## Matched star, different feedback

Let R and A,B,C,D be signs, with R fair. Given R=+1, write the leaf probability as 1/16 times its sign polynomial; for R=−1 negate all four leaf signs in that polynomial. Take rho=1/5 and start with the independent star polynomial ∏(1+rho X). Keep its constant, single, pair, and fourth-degree coefficients unchanged. In degree three replace ABC by coefficient 3rho/2 and ABD by zero, leaving ACD and BCD at rho³. (The monomials are not themselves replaced.) The smallest conditional probability is 157/20000, so this really is a full-support sign law.

The R-averaged law retains precisely the even monomials. All root-with-at-most-two-leaf marginals are unchanged by summing away the other leaves. Thus even an exact passive record of arbitrary leaf correlation statistics, combined with full root-labeled pairs, cannot distinguish this example from its homogeneous star.

A fixed triple with single coefficients rho and triple coefficient q≥0 has Bayes success
    1/2 + [max(2rho,rho+q) + |rho−q|]/4.
Indeed, the root-conditioned likelihood difference keeps only the odd terms, and one groups the first two signs by agreement. With q=0 or 3rho/2 the success is 13/20; with q=rho³ it is 81/125. Now read A,B, and select C on agreement (score 5rho/2) and D on disagreement (score rho). This gives 27/40, an adaptive gap of 1/40 over every fixed bank. Exhaustive exact recursion over all three-read policies confirms 27/40 is optimal for this specific example. The matched independent star has no gap.

## Universal cap without a fork law

In any sign-flip-symmetric finite observation law with fair root, for zero-one loss, the three-read gain over the best fixed bank is at most 1/4. Normalize the policy to be sign-equivariant: the first sign can be taken plus in its design, then the flipped policy used when the first sign is minus. The first two leaves are fixed; the third has only two choices, for agreement and disagreement. If B0 is the Bayes success of the first pair, let g+ and g− be the two branch improvements, *including* branch probabilities. Reading the agreement choice every time gets at least B0+g+, and reading the disagreement choice every time gets at least B0+g−. Hence the adaptive advantage is at most min(g+,g−)≤(1−B0)/2≤1/4. Early stopping cannot help because extra observations may be ignored.

This bound is attained: choose A,B independent fair signs, also independent of R. If A=B set C=R and D to independent noise; otherwise reverse the roles. Reading the correct third leaf is perfect. Fixed triples containing A,B are right on the designated half and only guess on the other half. Fixed triples containing C,D and one locator see no information about which sensor was selected; they are correct when C=D, and tie otherwise. All fixed triples therefore score 3/4. The latter example has zero-probability atoms; the matched-star example above has none.

## Archive links and next test

- [Digit-reversal reveal order](https://github.com/eliottcassidy2000/math/blob/615b279d9f8086ac1a0f500dc90a682003db498a/research/heraclitus-tree-leaf-digit-reversal-robust-reveal-order.md): balancing fixed windows does not constrain the two branch-dependent triple signs here, despite retaining all leaf-only data.
- [Hidden Mondrian folds](https://github.com/eliottcassidy2000/math/blob/0661f0dc96ad9a5f36ecded721ecac26fde029a0/research/mondrian-hidden-fold-higher-collision-moments.md): the analogue of checking the first hidden moment is to test labeled triple products, the first observables that distinguish these two stars.
- [Rule 30 stacked inverse tails](https://github.com/eliottcassidy2000/abstract-structures/blob/9e1b6fe77d3747c1eff09630f267d2a176b54d54/abstract-concepts/rule30-two-reverse-tail-law.md): matching a projected distribution does not preserve identities of transitions from a named input. Here the projection forgets R, and selecting the third leaf exposes the hidden association. A next concrete test is a positive binary broadcast DAG with one merge and independent local noise; the counterexample does not assert such a realization.

## Integer replay

```js
const signs=Array.from({length:16},(_,i)=>Array.from({length:4},(_,j)=>2*((i>>j)&1)-1));
function weights(n,d){return signs.map(x=>{const [a,b,c,e]=x;let two=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)two+=x[i]*x[j];const even=2*(d**4+n*n*d*d*two+n**4*a*b*c*e);const odd=2*n*d**3*(a+b+c+e)+3*n*d**3*a*b*c+2*n**3*d*(a*c*e+b*c*e);return [even+odd,even-odd];});}
function verify(w){const total=w.flat().reduce((s,x)=>s+x,0);const acc=(read)=>{const z={};for(let i=0;i<16;i++){const key=read(signs[i]); if(!z[key])z[key]=[0,0];for(let j=0;j<2;j++)z[key][j]+=w[i][j];}return Object.values(z).reduce((s,y)=>s+Math.max(...y),0);};return {min:Math.min(...w.flat()),total,fixed:[0,1,2,3].map(q=>acc(x=>x.filter((_,i)=>i!==q).join())),adaptive:acc(([a,b,c,d])=>[a,b,a===b?c:d].join())};}
const w=weights(1,5);
function dp(indices,remaining,k){if(!k){const sums=[0,1].map(j=>indices.reduce((v,i)=>v+w[i][j],0));return Math.max(...sums);}return Math.max(...remaining.map(q=>[-1,1].reduce((tot,b)=>tot+dp(indices.filter(i=>signs[i][q]===b),remaining.filter(x=>x!==q),k-1),0)));}
const v=verify(w), best=dp(signs.map((_,i)=>i),[0,1,2,3],3);
if(v.min!==157||v.total!==40000||String(v.fixed)!=="25920,25920,26000,26000"||v.adaptive!==27000||best!==27000)throw Error('replay');
console.log({ ...v, best });
```

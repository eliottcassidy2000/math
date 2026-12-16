# Sharp guard-cost envelope from failure and pass counts

Starting with the half-unit guard at its minimum, let M(W) be the least pooled normalized guard excess consistent with the pass/failure pattern W of positive odd wall heights. Following [Riemann's exact three-height reduction](https://github.com/eliottcassidy2000/math/blob/43927d1c3cbd8c37f60e9f44e696f9c04ac32339/research/gilbreath-half-guard-three-state-minimum-by-failure-pattern.md), optimize now over the ordering of f failures and p passes. The sharp minimum of M is f+(f mod 2); the sharp maximum is the same if p=0, and otherwise f+min(2f,p+1). Moreover M=f holds exactly when every failure run has even length. Hence for even f exactly binom(p+f/2,p) orders have minimum f.

These are statements for synthetic odd wall patterns. The prime-2 fixed initial pass can be prepended without charge; it is not counted in p. The estimate bounds the *best possible* budget for a given pattern, not the actual prime budget and not the budget of every realization of that pattern.

## Proof
Read the pattern backward with Riemann's differences (A,B) and states a=(1,1), b=(1,2), c=(0,0), d=(-1,0), e=(1,0), starting at a. A pass changes V(0) by zero. A failure changes V(0) by A+B. Thus the transitions are
```
state      a   b   c   d   e
P next     b   b   a   e   b
F next     c   d   a   a   e
F cost     2   3   0  -1   1
```
For the surplus E=M-f, assign potentials (0,0,1,2,0). On failures the surplus increment equals the potential change. On passes the discrepancy from the change is zero except for c→a (charge 1) and d→e (charge 2). This makes E nonnegative. Equality requires all failure runs to be even: starting from a or b, an even run returns to a, while an odd run ends at c or d, and the next pass or termination pays. State e cannot be visited without a charge. Conversely even runs give zero. Count them by distributing f/2 identical pairs between p+1 slots. A single failure run of odd length followed, in reverse reading order, by all passes costs E=1. This proves the lower envelope.

For the upper envelope, each failure increases raw surplus by at most 2, hence E≤2f. Subtract one per pass and compare the new edge increments to differences of the potentials (0,−1,1,1,0). Each edge increment is at most its potential difference. Thus E≤p+1.

Witnesses use reverse reading order. If p≥2f−1 and f≥1, start P to reach b, repeat FPP exactly f−1 times, then F. Extra initial passes can be added at b with no cost. This attains E=2f. In the nonsaturated range p<2f−1, for odd p=2k+1 use P(FPP)^k F, and for even p=2k use FPP(FPP)^(k−1) F. They attain E=p+1 with f=k+1. If p≥3, each witness visits e, where F is a zero-surplus self-loop and can supply any further failures. For p=1 use PF for odd f and FPF for even f, padding by initial FF pairs. For p=2 use FPPF for even f and FPFPF for odd f, with the same padding. The cases f=0 or p=0 are immediate. Each order is realizable by a synthetic odd wall, as in the source.

The identity E=terminal potential plus the two transition charges supplies an order-sensitive lower certificate without measuring a wall height: any proven odd run incurs at least one extra unit beyond its failure count. It does not establish that such runs occur or are absent on consecutive primes.

## Exact replay
```js
const P=[1,1,0,4,1], F=[2,3,0,0,4], inc=[2,3,0,-1,1];
const min=[[[0,0,0,0,0]]],max=[[[0,0,0,0,0]]];
for(let i=0;i<=80;i++){
 min[i]??=[];max[i]??=[];
 for(let j=0;j<=80;j++){
  if(i+j===0)continue;
  min[i][j]=P.map((s,k)=>Math.min(j?min[i][j-1][s]:Infinity,i?inc[k]+min[i-1][j][F[k]]:Infinity));
  max[i][j]=P.map((s,k)=>Math.max(j?max[i][j-1][s]:-Infinity,i?inc[k]+max[i-1][j][F[k]]:-Infinity));
  if(min[i][j][0]!==i+i%2||max[i][j][0]!==i+(j?Math.min(2*i,j+1):i%2))throw Error([i,j]);
 }
}
console.log('6,561 count pairs including the empty word');
```

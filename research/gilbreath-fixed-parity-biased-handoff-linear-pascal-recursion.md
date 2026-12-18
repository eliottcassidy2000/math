# Fixed-parity cooling under biased marks: exact linear-time probability

The [fair fixed-prime-parity calculation](hardy-gilbreath-cap-two-fixed-parity-handoff-distribution.md) gives 2^(-W) for W all-even windows of length D+1. Here each even position can have its own independent probability of carrying the maximum. The exact probability of cooling by depth D still takes O(n) arithmetic operations on an n-symbol tape, without enumerating folds or codewords.

Take an even cap M. Fix the parity tape and assume every even position independently chooses 0 or M, with arbitrary position-dependent probabilities. The odd entries can have any permitted odd height below M. By the [extreme-window lemma](https://github.com/eliottcassidy2000/abstract-structures/blob/b45316a308cef44a7c8dc324b06c85a3fd59d8c1/abstract-concepts/gilbreath-parity-only-odd-even-extinction-prime-tape.md), a surviving M is possible only inside an all-even run, where heights 0/M obey Pascal XOR. Consequently the global cooling probability is the product of probabilities that the binary string on each such run has Δ^D=0. Runs of length at most D need no test. The odd positions are true separators, not erasures.

## The weighted Pascal recursion

Assume D≥1 and a run length L>D. Set P to the smallest power of two ≥D. Words with Δ^D=0 are exactly prefixes of P-periodic words with first period in C_D(P), the span over F_2 of the first D Pascal columns. Indeed the leading coefficient of Δ^D is 1, so the initial D bits extend uniquely; Δ^P=0 implies period P. Conversely a word in that span has Δ^D=0, by Pascal. Since L>D, each allowed run comes from one coefficient choice, even when L<P.

Group the site probabilities by residue j modulo P. Give bit b at residue j weight w_j(b), the product of the chances of b at sites in its class (empty product 1). It remains to evaluate the total product weight of C_D(P). Split P=2H. By the Pascal block rule,
```
D≤H: C_D(2H) = {(u,u): u∈C_D(H)}.
D>H: C_D(2H) = {(u,u+v): u∈F_2^H, v∈C_(D−H)(H)}.
```
Replace each pair of weight vectors w_i,w_(i+H) by the pair
```
D≤H: w'(b)=w_i(b)w_(i+H)(b)
D>H: w'(b)=w_i(0)w_(i+H)(b)+w_i(1)w_(i+H)(1⊕b).
```
Recurse at half width, with degree D or D−H respectively. At width one evaluate the zero-only code if D=0, or sum both weights if D=1. The arithmetical work P+P/2+… is O(P), and P<2L. For D=0 simply ask that no input is M. This weighs genuinely inhomogeneous sites and exactly marginalizes hidden digits.

If D is itself a power of two the formula simplifies to the product over the D residue classes of “all 0” plus “all M” probabilities. E.g. a length-six run with identical maximum probability q cools by D=4 with probability [q²+(1−q)²]². In the fair case every constraint has cost one bit and the formula reduces to 2^(-max(0,L−D)) per run. More generally, if all site probabilities favor 0, the linear subspace event has probability at least the fair value: expand its indicator as the average of the dual characters, each with nonnegative expectation. The same is true if all favor M and D≥1, by complementing the run. Mixed biases need not have this monotonicity.

## Exact replay

```js
function combine(W,k){
 if(W.length===1)return k?W[0][0]+W[0][1]:W[0][0];
 const m=W.length/2;
 if(k<=m)return combine(W.slice(0,m).map((x,i)=>[x[0]*W[i+m][0],x[1]*W[i+m][1]]),k);
 return combine(W.slice(0,m).map((x,i)=>[x[0]*W[i+m][0]+x[1]*W[i+m][1],
   x[0]*W[i+m][1]+x[1]*W[i+m][0]]),k-m);
}
function select(L,D){
 const A=Array.from({length:L},(_,i)=>[BigInt(2+i%3),BigInt(1+i%4)]);
 let P=1;while(P<D)P*=2;
 const W=Array.from({length:P},()=>[1n,1n]);
 for(let i=0;i<L;i++)for(let b=0;b<=1;b++)W[i%P][b]*=A[i][b];
 let brute=0n;
 for(let x=0;x<2**L;x++){
  const bits=A.map((_,i)=>(x>>i)&1);
  let y=bits.slice();for(let j=0;j<D;j++)y=y.slice(1).map((b,i)=>b^y[i]);
  if(!y.some(Boolean))brute+=A.reduce((w,a,i)=>w*a[bits[i]],1n);
 }
 if(combine(W,D)!==brute)throw Error([L,D]);
}
for(let L=2;L<=12;L++)for(let D=1;D<L;D++)select(L,D);
```

The result computes the handoff distribution on a supplied parity tape; it does not establish that real prime half-gaps follow the artificial independent-height rule.

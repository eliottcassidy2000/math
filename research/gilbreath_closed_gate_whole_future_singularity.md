# With biased parity, closing the Gilbreath gate leaves a permanent history

Finite-cut hidden width and whole-future approximation are different problems. The [exact finite width result](https://github.com/eliottcassidy2000/math/commit/8f8b0c09ae9ca82fe76b210ca6baa58f510f1fdb) isolates a closed-gate parity bank. The [fixed-cut translation card](https://github.com/eliottcassidy2000/abstract-structures/blob/90f20d9aa63b44d6be166e8b010806e60b16f4ae/abstract-concepts/gilbreath-whole-future-translation-and-history-recovery.md) shows how an open-gate divided-bit difference is censored. By contrast, a parity difference is never censored. This gives an exact, discontinuous whole-future metric statement.

Let p=P(X odd), q=P(X=2 | X even), both in (0,1), for iid cap-two inputs. Fix the known cut length N≥1, let x be the old raw **parity** vector, and let u be the fresh iid Bernoulli(p) parity tape. Knowing the observed past determines x by triangular Pascal inversion. The recorded future parity, transformed by the inverse fixed-cut Pascal block, is the tape
```
 V_j = u_j xor (BAx)_j.
```
Here A is the old N-by-N Pascal block and B_(j,i)=binom(N+j,i) mod 2, as in the whole-future translation proof. Set M to the least power of two at least N. The mask BAx is M-periodic. The mapping from x to one mask period is injective: the rows of B over one period include all the low-residue rows 0 through N−1, on which the columns form a unitriangular matrix; A is invertible. A past with any 1 has a closed height-two gate; every nonzero parity vector is attainable and represents such a past. The open histories all have parity vector zero.

## A discontinuity at fair parity

If p≠1/2, take the frequency of ones on each residue of the infinite decoded parity tape. Almost surely it is p or 1−p according to the mask bit. Thus a single infinite forecast identifies x. All pairs of future laws with differing parity vectors are mutually singular; this holds between open and closed histories and between distinct closed parity histories, independently of q. If p=1/2, every closed history instead gives the *same* iid fair binary future, since any finite Pascal transform of fresh independent fair parity bits is uniform.

For p≠1/2 the exact number of common forecast laws needed to approximate the **closed histories only**, uniformly at a fixed cut in total variation epsilon<1, is
```
 ceil((2^N−1) / floor(1/(1−epsilon))).
```
The formula allows each history to take a randomized mixture of the entire bank. Indeed, on the disjoint almost-sure frequency sets S_x, the selected mixture must give S_x at least 1−epsilon. Some bank law must therefore give that much mass to S_x; one bank law can do so for at most floor(1/(1−epsilon)) histories. Conversely, group that many closed laws and take their uniform mixture, which has TV 1−1/group size from each constituent because the laws are mutually singular. In particular even stochastic state selection cannot save a state on this sector at epsilon<1/2, for any arbitrarily small nonzero parity bias. This is a whole-future, uniform-conditional requirement; it does not bound a finite-prefix generator or approximation averaged over histories. Finite windows can remain close when p is near 1/2.

## The open-to-closed distance when parity is fair

At p=1/2, let y be an open history's old raw **divided-even** word and let m=(BAy) on one period. Set a_i=(1/2) Pr(Z=m_i), for Z Bernoulli(q), and A_j=product_(i<j) a_i. The total variation between this open future and the common closed law is exactly
```
 1 − [ (1/2) sum_(j=0)^(M−1) A_j ] / (1−A_M).
```
Projection to parity maps the open law to the same iid binary law as the closed one. Hence the open law restricted to binary futures is dominated by the closed law, and TV is precisely the open probability of ever seeing height 2. For the binary-only open event, stop at the first fresh odd input J, where the output is 1. Before J all divided outputs must be zero, so the decoded fresh divided bits must equal m on that prefix. Its probability including the stop is (1/2) times the product of the corresponding a_i. Sum over J using the periodic mask. For q=1/2 this gives distance 1/3 for every open history, agreeing with the exact two-state law. For p≠1/2 the corresponding whole-future distance jumps to one, because the parity vector alone separates the two sectors.

All statements are for the iid model, not for consecutive prime gaps. The numerical replay checks the closed formula against its direct sum and the exact mask injectivity for every width through ten; it makes no empirical claim about prime parity frequencies.

```js
let checks=0;
for(let N=1;N<=10;N++){
 let M=2**Math.ceil(Math.log2(N));
 const P=(n,i)=>(n&i)===i;
 let masks=new Set();
 for(let x=0;x<(1<<N);x++){
  const old=Array.from({length:N},(_,n)=>{let b=0;for(let i=0;i<=n;i++)if(P(n,i))b^=(x>>i)&1;return b});
  const m=Array.from({length:M},(_,j)=>old.reduce((z,b,i)=>z^(P(N+j,i)?b:0),0));
  masks.add(m.join(""));
  for(const q of [1/5,1/2,4/5]){
   let prod=1,num=0;
   for(let j=0;j<M;j++){num+=prod/2;prod*=.5*(m[j]?q:1-q)}
   let brute=0,v=1;
   for(let j=0;j<140;j++){brute+=v/2;v*=.5*(m[j%M]?q:1-q)}
   if(Math.abs(brute-num/(1-prod))>1e-14)throw Error([N,x,q]);
   checks++;
  }
 }
 if(masks.size!==1<<N)throw Error("not injective");
}
console.log(checks);
```

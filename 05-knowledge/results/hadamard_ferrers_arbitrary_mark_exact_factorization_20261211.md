# Exact factorization selector for cloning any right-rail vertex

This continues the [last-R readout](https://github.com/eliottcassidy2000/math/blob/6e58f9b635aebc37e4ce75731cad37375cd20265/05-knowledge/results/hadamard_ferrers_one_hamilton_read_exact_clone_20261211.md). In a transitive rail word with apex s→L and R→s, mark any R, with word P R S. Define Q to be the word of L bits immediately to the left, read outward in increasing binary place values, and U to be the word of R bits immediately to the right, read outward likewise.

Define the explicit integer function

    F(q) = 1 + q + (number of runs of 1's in q)
           + sum_{j≥0, bit j of q is 0} floor(q/2^(j+1)).

Leading zeros contribute nothing, and F(0)=1. This is the Hamiltonian count for P R with empty suffix: the last R contributes q; an earlier R at distance j+1 contributes floor(q/2^(j+1)); endpoints and adjacent R→L contribute one plus the number of L runs in P.

## The arbitrary-mark law

Write H_m for the count after making the marked R a transitive block of length m. Then exactly

    (H_2-H_1)/2 = Q(1+U),
    H_m = H_1 + (2^m-2)Q(1+U),
    H_1 = F(Q) + F(U) - U - (U mod 2) - 1 + 2QU.

Inversions within P and within S do not change. Inversions ending at the mark contribute (2^m-1)Q. Those crossing the mark contribute 2^m Q U: the choices between the two endpoints include the full block. The endpoint and adjacent contributions from P R and S add with an overlap of exactly one: for S nonempty, the first-L indicator of S replaces the last-R indicator of P R; for an empty S, use H(S)=1. Thus H_1=F(Q)+H(S)-1+2QU. Reverse S and interchange L with R, which preserves Hamiltonian count by taking the converse. Append an R: the new inversion terms sum to U, and the endpoint correction is 1 precisely if S starts in R, i.e. U is odd. This gives H(S)=F(U)-U-(U mod 2), also valid when S is empty.

## Consequence for prescribed jumps and absolute centers

For a prescribed positive half-jump a, the exact list of attainable starting counts in this construction is obtained by taking every divisor d of a, then using Q=d and U=a/d-1 in the displayed formula. Every pair is physically realized: build P and S from the binary digits and prepend R's and/or append L's to balance the rail sizes if desired; these are neutral pads. Conversely every board provides precisely such a factorization. Cloning an L gives no extra cases, by reversing and interchanging rails.

In particular, if a=p is an odd prime, then there are at most two possible starting counts across all rail lengths and all choices of marked vertex: F(p) and F(p−1)+p+1. Examples: a=3 admits starts 5,9; a=7 admits 9,19; a=11 admits 15,31. The half-jump is multiplicative but the starting count retains separate digital statistics. This shows exactly what moving the mark buys; unrestricted padding cannot supply a third starting height at a prime slope.

Independent subset DP verified the two formulas for the uninflated board and the once-cloned board at every marked R of all 350 balanced rail words through t=5 (1,614 marked boards). Replay below.

```js
// Node.js. Exact all-Ferrers replay through t=5.
const assert=require("node:assert/strict");
function* interleave(t,l=0,r=0,w=[]){
  if(l===t&&r===t){yield w;return;}
  if(l<t)yield* interleave(t,l+1,r,[...w,l]);
  if(r<t)yield* interleave(t,l,r+1,[...w,t+r]);
}
const side=(u,t)=>+(u>=t);
function ham(w,t){
 const n=w.length+1,m=1<<n,S=n-1;
 const gt=(a,b)=>a===S?side(w[b],t)===0:b===S?side(w[a],t)===1:a<b;
 const dp=Array.from({length:m},()=>Array(n).fill(0));
 for(let a=0;a<n;a++)dp[1<<a][a]=1;
 for(let U=1;U<m;U++)for(let a=0;a<n;a++)if(dp[U][a])
   for(let b=0;b<n;b++)if(!(U>>b&1)&&gt(a,b))dp[U|1<<b][b]+=dp[U][a];
 return dp[m-1].reduce((a,b)=>a+b,0);
}
function polynomial(w,t,weight){
 const coeff=new Map(),add=(e,c)=>coeff.set(e,(coeff.get(e)||0)+c);
 add(0,+!side(w[0],t)+side(w.at(-1),t));
 for(let j=1;j<w.length;j++)if(side(w[j-1],t)&&!side(w[j],t))add(0,1);
 for(let i=0;i<w.length;i++)if(!side(w[i],t)){
   let e=0;
   for(let j=i+1;j<w.length;j++){
     const a=weight[w[i]],b=weight[w[j]];
     if(side(w[j],t)){add(e,1);add(e+a,-1);add(e+b,-1);add(e+a+b,1);}
     e+=b;
   }
 }
 return coeff;
}
function F(q){let n=q,r=0,d=0,prev=0;while(n){const b=n&1;if(b&&!prev)r++;if(!b)d+=n>>1;prev=b;n>>=1;}return 1+q+r+d;}
let check=0;
for(let t=1;t<=5;t++)for(const w of interleave(t))for(let p=0;p<2*t;p++)if(w[p]>=t){
 let Q=0,U=0;
 for(let i=0;i<p;i++)if(w[i]<t)Q+=2**(p-i-1);
 for(let i=p+1;i<2*t;i++)if(w[i]>=t)U+=2**(i-p-1);
 const H=ham(w,t);
 assert.equal(H,F(Q)+F(U)-U-(U%2)-1+2*Q*U);
 assert.equal(ham([...w.slice(0,p),w[p],...w.slice(p)],t),H+2*Q*(1+U));check++;
}console.log({check});
```

# The slowest proper eight-lane Markov fringe mask changes with bias

[Weil's bridge formula](https://github.com/eliottcassidy2000/math/blob/97c3264e3b58f9e129d1707c2c74e4acda563d95/research/weil-terminal-gilbreath-markov-bridge-exact-rates.md) reduces the worst-endpoint rate to the largest spectral radius among nonconstant terminal masks. [Cauchy's rank-one rearrangement](https://github.com/eliottcassidy2000/math/blob/e0d72e9763db830487fba31c79226eb10efb3079/research/cauchy-gilbreath-markov-full-bank-singleton-spectral-rate.md) selects a singleton for a full bank. A **proper** bank need not have a universal fastest-decaying or slowest-decaying named geometry: the *maximizer* for either five or six terminal reads on eight lanes changes from two isolated selected gaps to a contiguous four-gap run when the stationary bias passes an exact threshold.

Let 0<ρ<1 be the nontrivial eigenvalue of the two-state transition, and u be the square of the stationary sign mean. Up to rotation, reflection and complementation, the maximal spectral radius is attained as follows:

| Reads k | Sparse maximizer for u below the threshold | Maximizer above | Threshold |
|---:|---|---|---|
| 5 | 00010001 | 00001111 | ρ²(1+ρ)²/(1−ρ³)² |
| 6 | 00000101 | 00001111 | ρ²(1+ρ)²/[(1−ρ)(1−ρ⁵)] |
| 7 | 00000011 | same | none |
| 8 | 00000001 | same | none |

At the threshold the two listed candidates agree; if the threshold is at least one only the first region is relevant for a positive chain. Both regimes are realizable, e.g. at ρ=1/4. Seven reads are the even-weight low-mask bank, so the same contiguous-two conclusion actually holds at k=K−1 for every dyadic K≥4, by grouping at fixed weight and maximizing over the even counts.

## Exact signed trace comparison

Conjugate the reversible transition to the symmetric eigenbasis in which P=diag(1,ρ). A flip at a run boundary inserts D with diagonal (+sqrt(u),−sqrt(u)) and off-diagonal sqrt(1−u), after a possible sign gauging. For a mask having r cyclic runs of constant bits *counting both symbols*, write their lengths ℓ₁,…,ℓᵣ. The cyclic trace is that of the alternating product P^ℓ D. The expansion over the r intermediate two-state labels has term
```
(−1)^b ρ^q u^((r−d)/2) (1−u)^(d/2),
```
where q sums ℓ at labels 1, d counts changes of label, and b counts 1-to-1 steps. Thus it is a polynomial in ρ,u even if the chain is not symmetric under sign flip. All words here have the same determinant ρ⁸, so the spectral radius is nondecreasing in the absolute trace. The contiguous-run candidates have trace at least 2ρ⁴: a two-factor product of positive definite matrices has two positive eigenvalues.

The small certificate below proves that every competing signed trace, and its negative, is pointwise dominated by one of the tabulated candidates. It uses only nonnegative Bernstein coefficients on the unit square. Subtract sparse trace from contiguous-four trace; after dividing by 1−u the differences are respectively
```
−ρ²(1−ρ²)² + u(1−ρ)²(1−ρ³)²,
−ρ²(1−ρ²)² + u(1−ρ)³(1−ρ⁵).
```
The two positive factors give the thresholds in the table. A strict inequality between those traces gives the strict spectral comparison whenever the larger trace exceeds 2ρ⁴, as it does on this parameter range for the winner (the four-run trace is already strictly above 2ρ⁴ when u>0).

```js
const C=(n,k)=>k===0?1:n<k?0:C(n-1,k-1)+C(n-1,k);
function canon(w){
 const x=w.toString(2).padStart(8,"0"),arr=[];
 for(const y of [x,[...x].reverse().join("")])for(let i=0;i<8;i++){
  const z=y.slice(i)+y.slice(0,i);arr.push(z,z.replace(/[01]/g,b=>b==="0"?"1":"0"));
 }
 return arr.sort()[0];
}
function words(k){let a=[0];for(let r=8-k;r<8;r++){
 let v=0;for(let j=0;j<8;j++)if((j&r)===j)v|=1<<j;
 a=[...a,...a.map(w=>w^v)];
}
return [...new Set(a.filter(w=>w!==0&&w!==255).map(canon))];
}
function coeff(w){
 let t=[];for(let j=0;j<8;j++)if(w[j]!==w[(j+7)%8])t.push(j);
 const l=t.map((j,i)=>(t[(i+1)%t.length]-j+8)%8);
 const P=Array.from({length:9},()=>Array(5).fill(0));
 for(let m=0;m<1<<l.length;m++){
  let q=0,d=0,b=0;for(let i=0;i<l.length;i++){
   const x=m>>i&1,y=m>>((i+1)%l.length)&1;
   q+=x*l[i];d+=x!==y;b+=x&&y;
  }
  for(let j=0;j<=d/2;j++)P[q][(l.length-d)/2+j]+=(-1)**(b+j)*C(d/2,j);
 }
 return P;
}
const bern=P=>Array.from({length:9},(_,n)=>Array.from({length:5},(_,m)=>{
 let v=0;for(let i=0;i<=n;i++)for(let j=0;j<=m;j++)
  v+=P[i][j]*C(n,i)*C(m,j)*(3360/(C(8,i)*C(4,j)));
 return v;
})).flat();
const best=[["00010001","00001111"],["00000101","00001111"],["00000011"],["00000001"]];
for(let k=5;k<=8;k++){
 const ws=words(k),bs=best[k-5].map(w=>bern(coeff(w)));
 if(best[k-5].some(w=>!ws.includes(w)))throw Error(k);
 for(const w of ws){
  const v=bern(coeff(w));
  for(const sign of [-1,1])if(!bs.some(b=>v.every((x,i)=>sign*x<=b[i])))
   throw Error([k,w,sign]);
 }
}
```

The polynomial is a property of a stationary Markov comparison model. It does not identify the slowest empirical correlation of actual consecutive prime colors.

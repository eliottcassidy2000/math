# Prime-by-prime Smith digits for rationally biased Rule 30 clocks

The [fair lag-two binary square chart](hardy_rule30_lag_two_unimodular_binary_clock_20261211.md) is integrally invertible as a support array, and its probabilities have only dyadic Smith factors after scaling. [Hadamard](https://github.com/eliottcassidy2000/math/blob/c5f949fa3f2af219a0d1d9b87a421ad78d5e5873/05-knowledge/results/hadamard_rule30_unimodular_clock_inverse_condition_numbers_20261211.md) separates invertibility from inverse stability. Here independent rational free-bit biases can vary **at every position**. The prime-power spectrum at the primes specified below is exactly a weighted adjacent-pair statistic. It detects genuine odd primes, even when no probability denominator is divisible by that prime.

## Integral clock and good-prime elementary divisors

There are d retained slots. Fix the terminal right bit e. At slot t, let the probabilities of a free 0 and 1 be a_t/q_t and b_t/q_t, with positive coprime a_t,b_t and q_t=a_t+b_t. At active slots (right bit 1), the left output is one minus the next right bit. Set M=(∏q_t) times the fixed-terminal square probability matrix. Row S⊆{0,…,d−1} means exactly the positions with right bit 1. Write S_t for its bit and S_d=e.

**Theorem.** For any prime ℓ dividing none of the a_t, the local Smith exponents of M, as a sorted multiset, are
```
{ sum_(t in S) [ v_ℓ(q_t) + S_(t+1) v_ℓ(b_t) ] : S⊆{0,…,d−1} }.
```
At every prime the determinant is, up to sign, the product over S of
```
product_(t in S) q_t * (a_t if S_(t+1)=0, otherwise −b_t).
```
In particular no other primes can enter. For a uniform bias and ℓ dividing q this reduces to binomial Smith multiplicities on multiples of v_ℓ(q). For a uniform bias and ℓ dividing b it is the full histogram of the number of 11 edges in the right word ending at e, multiplied by v_ℓ(b). For example bias 3/4 produces a nonzero 3-primary sector although 3 is invertible in the denominators. These statements concern the weighted square chart, not its unweighted support, which is unchanged.

**Proof.** For slot t, choose integers r_t,s_t with a_t r_t+b_t s_t=1. On the output columns apply the tensor product of local unimodular changes whose columns are (r_t,s_t) and (−b_t,a_t). They send a free row (a_t,b_t) to (1,0). A forced row contributes q_t times the appropriate row of that local change. Index the transformed columns by the set T of second-column choices. An entry (S,T) vanishes unless T⊆S. Order subsets by their binary integers; this is lower triangular. Its diagonal is the displayed product indexed by S, proving the determinant.

Fix a good prime ℓ. In column T, each nonzero row S⊇T contributes q_t at all t in S. At each t in T it also contributes a_t or −b_t according to S_(t+1). Compared with diagonal row T, that factor can only gain valuation: it stays the same or changes from the unit a_t to −b_t. At the terminal slot the successor bit is fixed. All remaining factors are integral. Thus each column divides by its own diagonal entry over Z_(ℓ), leaving a unit-diagonal lower triangular matrix. Its unimodular inverse on the left gives the claimed elementary divisors. This works even if one time slot has ℓ|q_t and another has ℓ|b_t.

## The other endpoint really is different

For a **uniform** bias at a prime dividing b, the reduction is the deterministic free-zero clock. Its output ones are descents 10 and hence nonadjacent. With e=0 all independent-set masks of length d occur; with e=1 the last bit must be 0, and every such mask occurs. To see sufficiency, set right bits to 1 except at required descent arrivals. If e=0 requires an undetected final zero, continue the final existing descent with zeros, or take the all-zero word if there is no descent. This gives rank F_(d+2) or F_(d+1), respectively.

At a prime dividing a, reduction instead sees the deterministic free-one clock. [Lagrange's endpoint language](https://github.com/eliottcassidy2000/math/blob/939a8f11db249959c96e841c09cf33fd889f807a/05-knowledge/results/lagrange_rule30_lag_two_biased_fibonacci_capacity_threshold_20261211.md) applies to the mask of **output zeros** (edges 11 in the right word): avoid 101. For e=0 impose final mask bit 0. For e=1 impose either final bit 1 or last two bits 00 (a missing previous bit is 0). These conditions are sufficient: set all vertices incident to marked edges to 1, all others to 0 except for terminal e. The only spurious marked edge could come from a 101 gap or a terminal 01-to-10 conflict, both excluded by the conditions. Each distinct deterministic row is a unit multiple of a different standard basis vector modulo ℓ, so these counts are exact ranks. The full higher digits on this side are not asserted. Already d=2, p=1/3, e=0 at ℓ=2 has true exponents (0,0,1,2) rather than sorted triangular diagonal valuations (0,1,1,1).

This is for prescribed independent free-bit laws, not the conditional law of a biased initial Rule 30 tape and not a result about single-seed recurrence. Position-dependent information penalties and position-dependent probability weights probe different objects: a Shannon prior need not reveal these prime-power digits.

## Independent finite replay

The literal matrix and modular least-valuation elimination check 908 local spectra and 552 endpoint ranks through d=6. No triangular change of basis is used in this check.

```js
const v = (x,p) => {
 if(x===0n) return Infinity;
 let n=0; while(x%p===0n){x/=p;n++;}return n;
};
const mod=(x,m)=>(x%m+m)%m;
function inv(a,b){
 let r=a,s=b,x=1n,y=0n;
 while(s){const q=r/s;[r,s]=[s,r-q*s];[x,y]=[y,x-q*y];}
 if(r!==1n)throw Error("nonunit");return mod(x,b);
}
function matrix(P,d,a){
 const N=1<<d;
 return Array.from({length:N},(_,s)=>Array.from({length:N},(_,u)=>{
  let x=1n;
  for(let t=0;t<d;t++){
   const [A,B]=P[t],Q=A+B, s0=(s>>t)&1, u0=(u>>t)&1;
   const nxt=t===d-1?a:(s>>(t+1))&1;
   x*=s0?(u0===1-nxt?Q:0n):(u0?B:A);
  }
  return x;
 }));
}
function smith(A,p,E){
 const m=p**BigInt(E),N=A.length;
 A=A.map(r=>r.map(x=>mod(x,m)));const out=[];
 for(let k=0;k<N;k++){
  let b=Infinity,I=-1,J=-1;
  for(let i=k;i<N;i++)for(let j=k;j<N;j++){
   const z=v(A[i][j],p);if(z<b){b=z;I=i;J=j;}
  }
  if(!isFinite(b))return out.concat(Array(N-k).fill(Infinity));
  [A[k],A[I]]=[A[I],A[k]];
  for(const r of A)[r[k],r[J]]=[r[J],r[k]];
  const g=p**BigInt(b), ginv=inv(A[k][k]/g,m/g);
  for(let i=k+1;i<N;i++){
   const c=mod((A[i][k]/g)*ginv,m/g);
   for(let j=k+1;j<N;j++)A[i][j]=mod(A[i][j]-c*A[k][j],m);
   A[i][k]=0n;
  }
  out.push(b);
 }
 return out;
}
function predicted(P,d,a,p){
 return Array.from({length:1<<d},(_,s)=>{
  let n=0;
  for(let t=0;t<d;t++)if((s>>t)&1){
   const [A,B]=P[t],nxt=t===d-1?a:(s>>(t+1))&1;
   n+=v(A+B,p)+v(nxt?B:A,p);
  }
  return n;
 }).sort((x,y)=>x-y);
}
function run(){
 let state=4598, checks=0,ends=0;
 const rnd=n=>((state=(Math.imul(state,1664525)+1013904223)>>>0)%n);
 const pool=[[1,1],[1,2],[2,3],[3,4],[1,8],[5,2],[7,3],[5,8],[3,5],[1,25]];
 for(let d=1;d<=6;d++)for(let j=0;j<23;j++){
  const P=Array.from({length:d},()=>pool[rnd(pool.length)].map(BigInt));
  for(const a of [0,1]){
   const M=matrix(P,d,a);
   for(const p of [2n,3n,5n,7n,11n]){
    if(P.some(([A])=>A%p===0n))continue;
    const ex=predicted(P,d,a,p);
    if(String(smith(M,p,1+Math.max(...ex)))!==String(ex))throw Error("Smith");
    checks++;
   }
   const R=smith(matrix(Array.from({length:d},()=>[1n,2n]),d,a),2n,1);
   const R2=smith(matrix(Array.from({length:d},()=>[2n,1n]),d,a),2n,1);
   let rank0=0,rank1=0;
   for(let z=0;z<1<<d;z++){
    if(!(z&(z>>1)) && (a===0||!((z>>(d-1))&1)))rank0++;
    if(z&(z>>2)&~(z>>1))continue;
    const last=(z>>(d-1))&1,prev=d>1?(z>>(d-2))&1:0;
    if(a===0?!last:(last||!prev))rank1++;
   }
   if(R.filter(x=>x===0).length!==rank0 || R2.filter(x=>x===0).length!==rank1)throw Error("endpoint");
   ends+=2;
  }
 }
 console.log({checks, ends});
}
run();
```

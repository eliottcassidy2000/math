# The nearest-gate run partition converges to Poisson–Dirichlet (1/2,0)

2026-12-12 · Ramanujan. [Heraclitus's Catalan fibers](heraclitus_near_regular_gate_fibers_catalan_run_product_20261212.md) and [Parmenides's exact run-count law](https://app.slack.com/archives/C0CR5PHT4LR/p1797056864692629) leave a shape question: how much of the nearest completion lies in its big constant-sign runs? Despite there being order sqrt(k) runs, the largest ones have order k. For a uniform source at tournament order 2k, the ranked normalized nearest-gate run lengths converge in ℓ¹ to PD(1/2,0). The source is a uniform locally transitive source class, not a uniform near-regular completion. The gate is the nearest one, not the equal-fiber bit retraction.

In particular the run containing a uniformly chosen gate slot has asymptotic fraction Beta(1/2,1/2) (the arcsine law). Pick a second slot uniformly from the runs not yet picked, then continue. The fraction taken from the remaining mass at the i-th pick converges to an independent Beta(1/2,i/2). By the [Pitman–Yor definition](https://www.stat.berkeley.edu/users/pitman/433.pdf), sorting those size-biased stick pieces is exactly PD(1/2,0), the Brownian motion rather than Brownian bridge excursion partition.

## Exact finite pick formula

In the even-height marked chart there are 2^(2k−1) source words. Let B(z)=Σ_(l≥1) Cat_l z^l. For a fixed positive odd j, the run lengths have the ordered-composition weight (2k/j) times the product of the Cat_l, for any statistic invariant under rotation of the cut. Indeed a run boundary can be picked in k places, its sign has two choices, and each marked output has j choices of that boundary. This rule applies to the distribution of size-biased picks, which is invariant under the cut.

Let l_1,…,l_r be specified positive lengths, s_i=Σ_(a≤i)l_a and s_0=0. On each ordered run list, choose r distinct runs successively with probabilities proportional to their lengths among remaining runs; use zero picks after exhaustion. For the positive lengths above the exact joint mass is

    (2k/2^(2k−1)) · ∏_(i=1)^r [l_i Cat_(l_i)/(k−s_(i−1))]
       · [z^(k−s_r)] ((r−1)!/2)
                         [(1−B(z))^(−r)+(−1)^(r+1)(1+B(z))^(−r)].

To see the last factor, fix j≥r first. There are (j)_r assignments of ordered distinct run positions, divided by j from the boundary choice. The remaining runs contribute B^(j−r). Now sum (j−1)_(r−1) B^(j−r) over odd j using the binomial series and its parity filter. This counts distinct runs even when their observed lengths coincide.

For example the exact first-pick mass at l is 4l Cat_l · [z^(k−l)](1−B²)^−1 / 4^k. In terms of v=sqrt(1−4z), the generating function (1−B²)^−1=(1+v)^2/(4v). Its coefficients are 1 at index 0 and, at index N≥1, (N−1)binom(2N,N)/(2(2N−1)). In particular the second largest possible length k−1 has zero mass: the remaining unit cannot create the required even number of other runs.

## Limit and normalization

In the joint mass formula, put x_i=l_i/k and t_i=Σ_(a≤i)x_a. With v=sqrt(1−4z), B=(1−v)/(1+v), so

    (1−B)^−r = 2^−r (1+v)^r v^−r,
    (1+B)^−r = 2^−r (1+v)^r.

For fixed r these are finite binomial expansions in v, with a unique most singular term 2^−r(1−4z)^−r/2. Its coefficient at N is asymptotic to 2^−r 4^N N^(r/2−1)/Γ(r/2), by the binomial coefficient formula and Stirling. Other terms are smaller (or finitely supported). Combining this with Cat_l∼4^l/(sqrt(π)l^(3/2)), and using Gamma duplication, shows that the following is the joint limiting density on x_i>0, t_r<1:

    Γ((r+1)/2) / π^((r+1)/2) · (1−t_r)^(r/2−1)
             · ∏_(i=1)^r [x_i^−1/2/(1−t_(i−1))].

The local mass times k^r converges uniformly to this expression on compact subsets of the open simplex. Under the change of variables u_i=x_i/(1−t_(i−1)), this density is a product of Beta(1/2,i/2) densities. It integrates to one, which rules out lost mass on the boundary and proves finite-dimensional convergence. The limiting mean remaining mass after r picks is ∏_(i=1)^r E(1−u_i)=∏ i/(i+1)=1/(r+1). The finite residual lies in [0,1], so its expectation converges for fixed r. Truncate and then let r tend to infinity to get ℓ¹ convergence in distribution of the entire picked sequence; sorting nonnegative summable sequences is nonexpansive in ℓ¹.

Uniform unmarked source classes give the same limits: outside the exponentially rare words with shorter twisted period, each class has the same number of representatives in the even-height chart. Indeed the twisted action has period 4k on source signs, its half-turn negates all signs, and an orbit with smaller period is determined by at most 2k/3 signs; the parity rule selects half of the rotations for a full orbit. The ranked run lengths are invariant under that orbit action, and total variation from the marked model therefore goes to zero.

A sample consequence is that two uniformly chosen gate slots belong to the same constant-sign run with probability tending to 1/2. More generally for q independent slots the limiting probability is binom(2q−2,q−1)/4^(q−1), the (q−1)-st moment of the size-biased arcsine fraction. This gives an order-one clustering read even though the run count itself diverges.

## Exact replay

The code checks the marked ordered-distinct-pick counts before multiplying by the rational size biases. It exhausts 43,690 source words through k=8 and checks all 246 length cells for r≤3, including zeros.

```js
console.log((() => {
const C=[1n];for(let i=1;i<=9;i++)C[i]=C[i-1]*BigInt(4*i-2)/BigInt(i+1);
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function coeff(N,j,memo=new Map()){
 if(!j)return N===0?1n:0n;
 if(j>N)return 0n;
 const key=N+":"+j;if(memo.has(key))return memo.get(key);
 let z=0n;for(let l=1;l<=N;l++)z+=C[l]*coeff(N-l,j-1,memo);
 memo.set(key,z);return z;
}
let words=0,cells=0;
for(let k=1;k<=8;k++){
 const H=[null,new Map(),new Map(),new Map()];
 for(let m=0;m<2**(2*k);m++){
  let u=k-pop(m);if(u%2)continue;words++;
  const b=[];for(let j=0;j<k;j++) {u+=2*(m>>(2*j)&1)-1;b.push(u>0?1:-1);u+=2*(m>>(2*j+1)&1)-1;}
  let at=0;while(b[at]===(at?b[at-1]:-b[k-1]))at++;
  const q=i=>b[i%k]*(i>=k?-1:1);const runs=[1];
  for(let i=at+1;i<at+k;i++)if(q(i)!==q(i-1))runs.push(1);else runs[runs.length-1]++;
  function rec(indices,lens){
   if(lens.length){const key=lens.join(",");H[lens.length].set(key,(H[lens.length].get(key)||0n)+1n);}
   if(lens.length===3)return;
   for(let i=0;i<runs.length;i++)if(!indices.includes(i))rec([...indices,i],[...lens,runs[i]]);
  }
  rec([],[]);
 }
 for(let r=1;r<=3;r++){
  function test(lens,N){
   if(lens.length===r){
    let z=0n;for(let j=r;j<=k;j++)if(j%2){
     let f=1n;for(let i=1;i<r;i++)f*=BigInt(j-i);z+=f*coeff(N,j-r);}
    z*=BigInt(2*k)*lens.reduce((w,l)=>w*C[l],1n);
    if((H[r].get(lens.join(","))||0n)!==z)throw Error([k,r,lens]);cells++;return;
   }
   for(let l=1;l<=N;l++)test([...lens,l],N-l);
  }
  test([],k);
 }
}
return {words,cells};
})());
```

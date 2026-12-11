# Rule 30's fastest guard becomes a difference matrix over a prime alphabet

[Hadamard's exact OR guard](https://github.com/eliottcassidy2000/math/commit/adf047e45318ff9cd9763a30447ce7d889cb3714) has a prime-alphabet counterpart: the fastest signal carries its *nonzero increment*, not just an alive/dead bit. A (p−1)×(p−1) matrix gives exact fastest-edge influence. The resulting period bounds use no acyclicity assumption. When the farthest input is permutive (a bijection for any fixed other inputs), overlapping cones expose independent equations and the lower clock scale jumps from logarithmic to linear. These last assertions concern the indicated class of gates, not a stronger exponent for binary Rule 30 itself.

## Frontier theorem

On F_p take a one-sided radius-R triangular map
    (Tx)_i = x_i + g(x_(i−R), …, x_(i−1)).
The negative-index background is fixed, and finite prefixes are autonomous. For a,b≠0 in F_p put

    Q_(a,b) = p^(−R) #{(u,v)∈F_p × F_p^(R−1) : g(u+a,v)−g(u,v)=b}.

For an independent uniform seed, the probability that changing x_j by a≠0 changes (T^P x)_(j+RP) is exactly (Q^P 1)_a. More strongly, every surviving increment path has probability equal to the product of its matrix entries. One may instead include zero as an absorbing state and get its entire terminal law.

Indeed the difference can never pass j+Rt at time t. The sole perturbed input that can affect j+R(t+1) on the next step is the farthest one, at j+Rt. For the unperturbed seed, the R values seen at time t in positions j+Rt through j+Rt+R−1 form a triangular transform of the fresh R seed values in that block, conditional on all lower initial values. This is a bijection because each time-t value is its own initial value plus a function of lower values. Thus the R values are conditionally independent and uniform as a vector, while the incoming increment is already fixed by earlier blocks. The OR gate recovers the scalar 1/2.

A one-step yes/no read can lose the clock. In F5 take g(u,v)=v+c·1_{u∈{1,2}}, for c=1 or 2. In the two increment classes ±1 and ±2, the survival matrices have respectively rows (2,0),(4,0) and (0,2),(0,4), all divided by 5. Thus both gates have the same one-step survival for **every** nonzero increment. For initial increment 1 their P-step survivals are (2/5)^P and (2/5)(4/5)^(P−1). The relabeling of increments, invisible to the one-step guard, changes the exponential rate.

## Period consequence

The discrepancy at a reader cancels its own seed digit, so it depends only on its RP lower seed digits. When the change by a survives, at least one of the two seed blocks gives nonzero discrepancy. The map adding a to x_j preserves uniform measure, giving failure probability at least (Q^P 1)_a/2. Disjoint reader windows therefore give

    Pr(T^P returns on N bits) ≤ exp(−⌊(N−1)/(RP)⌋ (Q^P 1)_a/2).

If 0<ρ<1 is the spectral radius of Q, choose a coordinate a of positive mass in a nonnegative Perron vector. Normalizing its maximum to 1 gives (Q^P 1)_a ≥ cρ^P for c>0. All finite prefix orbit lengths are powers of p: inductively a return over a lower prefix adds a fixed element to the next coordinate, of order 1 or p. Test just the largest p-power below (1−ε) log(N)/log(1/ρ). The error is summable, as its exponent grows at least as a constant times N^ε/log N. Hence the period eventually exceeds that threshold almost surely. At ρ=1 the same argument works for c' N/log N with sufficiently small positive c'. At ρ=0 there is no conclusion from the fastest-front test.

## When the farthest input is always a bijection

The condition that g(·,v) is a permutation for each v is the usual [extreme-input permutivity](https://content.wolfram.com/sites/13/2018/02/09-6-4.pdf#page=3). Conditional on all other seed coordinates, the reader discrepancy is a bijection of the farthest seed coordinate, by composing the frontier permutations. Now keep the last RP seed digits fixed, and read the N−RP discrepancies at positions RP,…,N−1 in reverse order. Each fixes exactly one new digit, in reverse order from N−1−RP down to 0. Thus these discrepancies are **jointly uniform even though their cones overlap**. In particular the whole-prefix return probability is at most p^(−(N−RP)) when RP≤N. Using the largest p-power below (N−K log_p N)/R, with K>2, gives failure of return eventually almost surely and a linear lower clock scale. The argument does not claim that arbitrary nonpermutive gates with ρ=1 achieve this sharper bound.

## Exact replay

The code compares the full Markov survival count with direct repeated updates from every seed window at the stated horizons. The reported matrices have integer entries before division by p^R.

```js
function verify(p,R,g,K){
 const m=x=>((x%p)+p)%p, n=p-1;
 const A=Array.from({length:n},()=>Array(n).fill(0));
 for(let w=0;w<p**R;w++){
  let y=w;const t=[];for(let i=0;i<R;i++){t.push(y%p);y=Math.floor(y/p);}
  for(let a=1;a<p;a++){
   const t1=[...t];t1[0]=m(t1[0]+a);const b=m(g(t1)-g(t));if(b)A[a-1][b-1]++;
  }
 }
 let pred=Array(n).fill(1);
 for(let k=1;k<=K;k++){
  pred=A.map(v=>v.reduce((s,c,j)=>s+c*pred[j],0));
  const N=R*k,got=Array(n).fill(0);
  const step=(u)=>u.map((x,i)=>m(x+g(Array.from({length:R},(_,j)=>u[i-R+j]??0))));
  for(let w=0;w<p**N;w++){
   let y=w;const u=[];for(let i=0;i<N;i++){u.push(y%p);y=Math.floor(y/p);}u.push(0);
   function at(a){let z=[...u];z[0]=m(z[0]+a);for(let t=0;t<k;t++)z=step(z);return z[N];}
   const b=at(0);for(let a=1;a<p;a++)got[a-1]+=+(at(a)!==b);
  }
  if(got.some((g,j)=>g!==pred[j]))throw Error("influence");
 }
 return A;
}
console.log(verify(2,2,([a,b])=>a|b,5));
console.log(verify(3,2,([a,b])=>a*a+b,4));
for(let c of [1,2])console.log(verify(5,2,([a,b])=>(a===1||a===2?c:0)+b,3));

```

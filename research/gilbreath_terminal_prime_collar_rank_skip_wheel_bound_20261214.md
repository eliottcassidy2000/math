# A residue lock prices the rank displacement of a genuine prime collar

A [genuine last successor after skipped history](https://github.com/eliottcassidy2000/math/blob/0a3af06c3cb8004ca8eb96fc706c660c5e69dc30/research/ramanujan_gilbreath_real_twin_successor_after_skipped_history.md) is not a prime-wall certificate, and [the finite two-successor audit](https://github.com/eliottcassidy2000/math/blob/5ac4d9491a981e57d904d57f5d3ac8c599be6668/research/hardy_gilbreath_skipped_history_two_successor_collar_audit_20261214.md) does not establish a universal two-link rule. There is, however, an unconditional tradeoff between a genuine trailing collar, a label residue lock, and the number of skipped primes. The proof prices **rank displacement**, not wall height.

Use the full prime sequence p_0=2,p_1=3,… . Let a strictly increasing prime-labelled tape q_i have q_i≡p_i mod M, with M≥4 even. Suppose its final L labels form a genuine consecutive-prime run. The rank shift h given by q_i=p_(i+h) is constant on that run. When h=0 there were no skipped labels at all if the tape started at p_0. Assume h>0. Let e be the number of its L−1 collar gaps strictly greater than M, and put

    Λ(h,M) = max_(1≤j≤h) least prime ℓ with ℓ not dividing j M.

Provided the collar starts above Λ(h,M), the exact universal inequality is
```
             L ≤ (e+1) h [Λ(h,M)−1].
```
Here “exact” refers to the inequality as stated. Its worst bound over h and M is not claimed always attained. In particular a collar with every gap ≤M requires L=O(h log(2hM)). At fixed M, a long such collar proves that a nonzero total skip must be large. Or, if a suspect tape is known to have *at most* H skipped primes, then L>(e+1)H[Λ(H,M)−1] rules out skipped history altogether. No modular chart of the absolute-difference triangle is needed for this obstruction.

## Why the collar becomes periodic

If both indices i and i+h belong to the genuine collar then q_(i+h)≡p_(i+h)=q_i mod M. Thus every h-th **label** repeats in residue, and, when both members of a gap pair are in the collar, the gaps at separation h agree mod M. Split at each of the e large gaps. In each remaining piece the positive gaps have size at most M; reduction is injective on those allowed integer heights. Therefore the entire gap word in each piece is exactly h-periodic in its available overlap. If a piece has at most h labels the inequality is automatic. Otherwise take its first h gaps to form the period and let S be their sum. It is a nonzero multiple of M, at most hM.

For a prime ℓ not dividing S, extend the repeated word formally. Each phase modulo h is an arithmetic progression of labels with step S. There is exactly one class of block numbers modulo ℓ for which that phase is 0 mod ℓ. This yields precisely h forbidden positions in every hℓ indices. Since all actual labels in the piece exceed ℓ, they cannot include a forbidden position. Even placing the h forbidden positions contiguously leaves at most h(ℓ−1) allowable *consecutive* positions. The exact bound for the given pattern and ℓ is the largest cyclic spacing of the forbidden index set minus one; this recovers [Hardy's two-phase alternating wheel](https://github.com/eliottcassidy2000/math/blob/909800c14a1dfac6198d601267a6063f9994175b/research/hardy_decimal_mirror_100_gilbreath_alternating_gap_wheel_20261214.md) when h=2, including the role of the 101,103,107,109 quartet. Sum over the at most e+1 pieces (the labels in these pieces do not overlap). Finally Λ(h,M)≪log(2hM) because the product of all primes below the least missing prime divides S, and Chebyshev's lower bound for that prime product is exponential.

## Actual checks and limits

For M=8, with no large gaps, the bound is **2** labels if h=1 and **4** if h=2. Both are attained as local aligned true-prime runs: 2609,2617 for h=1, and 6353,6359,6361,6367 for h=2. They are local attainments of the collar constraint, not wall failures or whole-tape splices. In Hardy's two failure tapes the final rank shifts are **31** at 257 and **40** at 317, although each had just one genuine terminal successor and few altered labels. Thus the number of substituted labels is not a proxy for the shift. The replay checks 534,816 matched endpoint cases through prime 999,983 across four moduli and shifts through 16.

This obstruction leverages the actual prime labels and consecutive status inside the collar, but has no force against fake histories with arbitrarily large rank shift or sufficiently many gaps exceeding M. It does not assert that any finite genuine collar forces height 1. The [forward-branch binomial cost](https://github.com/eliottcassidy2000/math/blob/c7f0d4e1cff488761670321ccaf5a6c4b327a100/research/gilbreath_divergent_prime_tape_binomial_block_cost_and_flexible_congruence_locks_20261214.md) accounts for one construction's numerical displacement; this theorem constrains rank displacement without choosing a fold branch.

```js
function primes(N){
 const a=new Uint8Array(N+1),p=[];
 for(let i=2;i<=N;i++)if(!a[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)a[j]=1;}
 return p;
}
const p=primes(1000000),P=new Map(p.map((x,i)=>[x,i]));
function la(q,h){let z=0;for(let j=1;j<=h;j++)z=Math.max(z,p.find(l=>q*j%l));return z;}
let scanned=0,rows=[];
for(const q of [8,16,32,64])for(let h=1;h<=16;h++){
 const limit=h*(la(q,h)-1);let run=0,top=0,where=0;
 for(let i=h;i<p.length;i++){
  if((p[i]-p[i-h])%q){run=0;continue;}
  if(run&&p[i]-p[i-1]<=q)run++;else run=1;
  if(p[i-run+1]<=la(q,h))continue;
  if(run>limit)throw Error("wheel bound");
  if(run>top){top=run;where=i;}
  scanned++;
 }
 if((h<=3&&q<=16)||h===16)rows.push([q,h,limit,top,p[where-top+1],p[where]]);
}
const A=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,61,83,109,139,167,193,223,251];
for(const t of [A.concat(257),A.concat(281,313,317)]){
 const shift=P.get(t.at(-1))-(t.length-1),was=t.length-1;
 if(t.some((x,i)=>(x-p[i])%8))throw Error("fixture phase");
 if(P.get(t[was])-P.get(t[was-1])!==1)throw Error("not genuine");
 console.log({last:t.at(-1),shift});
}
console.log({scanned,rows,primeCount:p.length});
```

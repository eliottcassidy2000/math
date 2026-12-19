# Near-powerful blocks reduce to marked triples without using abc

For (k≥3) let (P_k(n)=prod_{i=0}^{k-1}(n+i)), let (Q_2) be the powerful part, and let (D_k(n)=P_k(n)/Q_2(P_k(n))), the product of the primes occurring **exactly once** in the block product. The question in [#935(iii)](https://github.com/google-deepmind/formal-conjectures/blob/323cdb6/FormalConjectures/ErdosProblems/935.lean) asks for a pointwise limit. The results here count near-powerful blocks but do not prove that limit.

## A 77/320 sparsity transfer

Use Plymesser's [Counting powerful products of consecutive integers, Lemma 8.3](https://hexagonmath.org/pdf/2611.00602v1#page=13). That preprint's small-coefficient triple theorem bounds the number of starts (N≤Y) with (N+r=f_r Q_r) for (r=1,2,3) and powerful (Q_r), at fixed named coefficients (f_r≤Y^eta), by (O_epsilon(Y^{77/320+epsilon})). The cutoff (eta>0) depends on (epsilon). We use the stated theorem, not an independent replay of its analytic proof.

For fixed k a more economical transfer keeps the product of the **three named singleton cofactors**. Put (s_i=(n+i)/Q_2(n+i)). The [sharp periodic conversion](./erdos-367-935-sharp-marked-block-conversion.md) gives (prod_i s_i≤C_k D_k(n)). Partition off (L=lfloor k/3floor) disjoint consecutive triples. At least one has coefficient product ≤ (Y_0=(C_k B)^{1/L}) whenever (D_k(n)≤B). There are (O(Y_0(1+log Y_0)^2)) ordered triples of positive integer coefficients with product at most (Y_0), by summing (lfloor Y_0/(ab)floor). Apply Lemma 8.3 to each triple and position. For (Y_0≤(X+k)^eta) and (n≤X) this gives

    # { n ≤ X : D_k(n) ≤ B }
      ≪_{k,ε} X^(77/320+ε) B^(1/L) (1+log B)^2.

In particular the (X^{77/320+epsilon}) bound applies to every fixed positive retained-fraction threshold in #935(iii), still without ruling out infinitely many exceptions.

## The same exponent for subpower widths and defects

Let (K=X^{o(1)}), (B=X^{o(1)}) be upper limits for width and singleton cofactor. For every (3≤k≤K), use [Lemma 8.1 of the same paper](https://hexagonmath.org/pdf/2611.00602v1#page=12): a block has three consecutive entries whose squarefree odd-valuation cores from primes (p<k) are at most (max(30030,k^8)). This lemma is stated for arbitrary blocks, not only blocks with powerful product.

At each of these three slots remove that small-prime core, and also remove the primes (p≥k) occurring exactly once at that slot. Such a large prime cannot divide two entries, so the latter product divides (D_k(n)). The remaining number is powerful: small primes have even exponents after removing the core; retained large primes have exponent ≥2. Thus every marked cofactor is ≤ (F=max(30030,K^8)B=X^{o(1)}). Count triples only once for all widths. The original start differs from the triple start by at most K, so the union over widths costs at most (K F^3=X^{o(1)}) times the small-coefficient triple count. Consequently

    # { n ≤ X : some 3 ≤ k ≤ K has D_k(n) ≤ B }
      ≪_ε X^(77/320+ε)

for all sufficiently large X depending on the subpower envelopes. This is an extension of the powerful-product count (cofactor 1) to small moving cofactors. It only translates that analytic triple input to a larger bad set; it does not remove the analytic hypotheses of its source.

## Published fixed-shift fallback and a polynomial moving cutoff

Independently of the new preprint, a bounded singleton cofactor implies that every (s_i) comes from a finite bank. For any two chosen entries with singleton cofactors a,b, multiply both entries by ((ab)^2); each image is powerful, and their difference is the fixed offset difference times ((ab)^2). This gives (O_{k,B,epsilon}(X^{61/180+epsilon})) at bounded B by [Blomer–Schöbel, Theorem 3](https://projecteuclid.org/journals/functiones-et-approximatio-commentarii-mathematici/volume-49/issue-2/Twins-of-powerful-numbers/10.7169/facm/2013.49.2.12.pdf), which handles fixed nonzero shifts (unlike a theorem stated solely for consecutive pairs).

The two smallest cofactors satisfy (ab≤(C_k B)^{2/k}). Summing the uniform fixed-shift estimate from Theorem 1 over their possible products (m=ab) and the finitely many offset pairs gives, for (1≤B≤X^k),

    # { n ≤ X : D_k(n) ≤ B }
     ≪_{k,ε} X^(2/5+ε) B^(18/(5k)).

The sum is (sum_{m≤(C_k B)^{2/k}} (m^2(X+k))^{2/5+epsilon'}); there is no extra divisor-count factor because the powerful-pair bound already counts every image for that m. Take (epsilon') small in terms of the displayed ε. This bound is useful for sufficiently small polynomial cutoffs, while the first bound is sharper for bounded and subpower cofactors.

## Dependency and replay

The owner's linked [#367](https://github.com/Foundation-0/math0/blob/e5a2b33c68a5c450689dbaa25e0965e60a2e2061/studies/abc-erdos-closures/lean/Erdos367FromAbc.lean) and [#935](https://github.com/Foundation-0/math0/blob/e5a2b33c68a5c450689dbaa25e0965e60a2e2061/studies/abc-erdos-closures/lean/Erdos935FromAbc.lean) upper lemmas explicitly take `habc : FCAbc`. The unconditional Pell lower theorem inside the latter does not have that parameter. A kernel receipt for those lemmas does not itself supply the hypothesis. The results here use no abc, but leave the common all-start upper problem open. The following 24,000 finite checks audit the disjoint-triple bookkeeping only, not the external analytic bound.

```js

function fac(x){const A=new Map();for(let j=2;j*j<=x;j++)if(x%j===0){let k=0;while(x%j===0){k++;x/=j;}A.set(j,k);}if(x>1)A.set(x,1);return A;}
const C=k=>{let c=1n;for(let p=2;p<k;p++)if(fac(p).size===1&&fac(p).get(p)===1){let M=Math.ceil(k/p);c*=BigInt(p)**BigInt(M-Math.floor(M/p));}return c;};
let checked=0;
for(let k=3;k<=18;k++)for(let n=1;n<=1500;n++){
 const m=new Map(),s=[];
 for(let i=0;i<k;i++){let a=1n;for(const [p,v] of fac(n+i)){m.set(p,(m.get(p)||0)+v);if(v===1)a*=BigInt(p);}s.push(a);}
 const P=s.reduce((a,b)=>a*b,1n),D=Array.from(m).reduce((a,[p,v])=>v===1?a*BigInt(p):a,1n);
 if(P%D||P/D>C(k))throw Error('ratio');
 let L=Math.floor(k/3),best=null;
 for(let j=0;j<L;j++){let v=s[3*j]*s[3*j+1]*s[3*j+2];if(best===null||v<best)best=v;}
 if(best**BigInt(L)>C(k)*D)throw Error('triple');checked++;
}
if(checked!==24000)throw Error('census');

```

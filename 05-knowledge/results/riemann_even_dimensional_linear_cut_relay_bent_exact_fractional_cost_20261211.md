# Exact fractional relay price in every even binary dimension

2026-12-11. In the [balanced relay-board dictionary](riemann_crossing_relay_fractional_eight_thirds_pentagon_petersen_20261211.md), replace the four rows by F₂^d and put one column for every nonzero linear direction on each side of the same horizontal split. Write N=2^d. For every even d≥2 its exact fractional effective alphabet is

    4/(1+1/sqrt(N)).

The optimum independent sets are **exactly** the bent row splits with each column taking its unique majority. This proves the general even-dimensional law behind the four-row value 8/3 and the sixteen-row value 16/5. It is the fixed local-receiver block query model, not a cost for arbitrary planar circuits.

## 1. The relay independent-set problem is missing-DC Walsh excess

An independent set in a row lies entirely on one of the two sides. Assign a sign f(x) to each row to indicate its chosen side; assign an empty row arbitrarily. For a nonzero direction a, each of its two columns takes the majority of that cut among the rows assigned to its side. Because the full cut is balanced, the two cut imbalances on the assigned sides are opposite, each of magnitude |W_f(a)|/2, where W_f(a)=Σ_x f(x)(−1)^(a·x). The best total over those two columns is N/2+|W_f(a)|/2. Thus

    α = (N−1)N/2 + (1/2) max_f Σ_(a≠0)|W_f(a)|.

The graph is vertex-transitive: translations move any row, invertible linear maps act transitively on nonzero directions, and the sides can exchange. Thus averaging a maximum independent set under these automorphisms gives the fractional coloring of weight 2N(N−1)/α, which the cardinality lower bound matches. The OR block-query argument also directly realizes the corresponding rate: sample independent products of these translates and cover all input words with only a logarithmic size overhead.

## 2. Odd coefficient parity proves the sharp even-dimensional bound

Let h=sqrt(N)=2^(d/2). Dualize the absolute values: choose signs g(a) for every nonzero direction, and set g(0)=0. For each x put S_x=Σ_(a≠0)g(a)(−1)^(a·x). Then the desired maximum is max_g Σ_x |S_x|. Every S_x is odd, because it is a sum of N−1 signs; h is even. Parseval gives Σ S_x²=N(N−1). Therefore

    N ≤ Σ_x (|S_x|−h)² = 2N²−N−2h Σ_x |S_x|.

It follows that Σ |S_x|≤(N−1)h. A bent function attains the same nonzero-coordinate sum in the primal problem. For an explicit one, split the rows as x=(u,v) in F₂^(d/2)×F₂^(d/2) and take f(u,v)=(−1)^(u·v); summing first over v gives every Walsh magnitude h. Hence α=(N−1)(N+h)/2 and the claimed fractional alphabet follows.

For equality classification, every maximizing g has |S_x|∈{h−1,h+1}. In addition the S_x are all congruent mod 4. For x≠0, the difference from S_0 is twice a sum of N/2 signs, which is even because d≥2. Among the four candidate values ±(h−1),±(h+1), either odd residue class consists of exactly a pair of values ±h plus one common constant in {−1,1}. Restore the missing coefficient g(0) as the negative of that constant. The completed Boolean spectrum's Walsh transform then has magnitude h everywhere, so the completion is bent. Conversely deleting the DC sign from a bent Boolean spectrum attains equality.

For a maximizing primal f, take a dual g realizing the absolute values. Equality implies f(x)=sign S_x at each x. The restored bent Walsh transform has the same sign as S_x, since h≥2; therefore f is the dual bent function. This proves that **all** maximizing row splits are bent, not just that some bent splits work. Each column then has a strict majority. No row can be empty in a maximum independent set: reassigning such a row would give another maximizing split by flipping one bent bit, which changes every Walsh coefficient by ±2 and cannot preserve bentness. Thus the maximum independent sets and the bent splits correspond bijectively.

## Comparison and replay

With a DC coefficient retained, the elementary bound would be the usual flat Walsh maximum. Removing one coefficient makes odd parity the decisive extra constraint; Parseval alone gives a weaker estimate. Compare the [marked row parity on switching tournaments](riemann_tournament_signed_switching_cycle_syndrome_artin_20261211.md) and the [level-11 graph/torsion distinction](riemann_petersen_critical_order_residue_gluing_and_tate_test_20261211.md): a globally omitted degree of freedom can change the integral readout without changing its ambient vector-space size.

The replay exhausts all functions for d=2 and d=4, giving maximizing split counts 8 and 896, and checks explicit bent witnesses for d=6 and d=8. The proof imposes no finite dimension cutoff among even d; odd d is a different extremal problem.

```js
const pop=x=>{let p=0;for(;x;x&=x-1)p^=1;return p};
function walsh(f){const a=f.slice();for(let s=1;s<a.length;s*=2)for(let i=0;i<a.length;i+=2*s)for(let j=0;j<s;j++){
 const x=a[i+j],y=a[i+s+j];a[i+j]=x+y;a[i+s+j]=x-y;
}return a;}
for(const d of [2,4,6,8]){
 const n=1<<d,h=1<<(d/2),f=Array.from({length:n},(_,x)=>1-2*pop((x&(h-1))&(x>>(d/2))));
 if(walsh(f).some(v=>Math.abs(v)!==h))throw Error('bent witness');
 if(d<=4){
  let B=0,E=0;
  for(let m=0;m<2**n;m++){
   const W=walsh(Array.from({length:n},(_,x)=>1-2*(m>>x&1))),s=W.slice(1).reduce((u,v)=>u+Math.abs(v),0);
   if(s>B){B=s;E=0} if(s===B)E++;
   if((s===(n-1)*h)!==W.every(v=>Math.abs(v)===h))throw Error('classification');
  }
  if(B!==(n-1)*h)throw Error('maximum');
  console.log(d,B,E);
 }
}
```

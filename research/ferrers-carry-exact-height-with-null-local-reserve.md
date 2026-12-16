# Exact coefficient budgets in the one-choice Ferrers carry fiber

[Hadamard's marked Ferrers box](https://github.com/eliottcassidy2000/absolute-shtuka/commit/03d94859d0ad4f32e9f67a1078bb10d6a328f0c8) prices how many monomials are needed to synthesize the marked primitive coefficient. [Ramanujan's sharp general bound](https://github.com/eliottcassidy2000/absolute-shtuka/commit/145577a4eed5f6da8c395d88c1b487f3b052f58d) bounds a coefficient norm in a divisibility-ordered carry model. Here the first marked layer has an exact norm-and-support law, and a monomial divisible by every local prime can improve the global optimum. The source bridge is the [M70673 generic-tuple model crosswalk](https://github.com/eliottcassidy2000/absolute-shtuka/commit/5ba00f8446c87054405f12a9761d182552cc3b93). This is not a bound for the released Lean size predicate.

Let n_1,...,n_m be pairwise coprime odd integers at least 3 (possibly prime powers). Use the Hadamard chart with coefficient n_i in the Y_i variable, base B>2(m+1), marked exponent 2 sum B^i, cap m+1. The exhaustive row at the mark is M and M/n_i, M=product n_i: at each address digit choose Y_i or X_i squared; at most one square fits the cap. Every n_i divides all marked coefficients except M/n_i. Thus every integral lift of 1 at the mark uses all m singleton monomials. The extra all-divisible monomial, with coefficient M, may be allowed or forbidden.

Write c_i for the uniquely centered integer inverse of M/n_i modulo n_i, and write tau=(sum c_i M/n_i−1)/M. Each singleton coefficient is necessarily b_i=c_i+n_i k_i. Without reserve the entire integral equation is sum k_i=−tau. With reserve b_0 on the monomial M it is sum k_i+b_0=−tau. This is the one integer carry that the local unit readings do not impose.

## Exact peak coefficient and lift counts

For peak cap H, define L_i=ceil((-H−c_i)/n_i), U_i=floor((H−c_i)/n_i). A lift exists iff no interval is empty and -tau lies between sum L_i and sum U_i; allowing the reserve widens those endpoints by H. This is exact because the Minkowski sum of integer intervals has no holes. It also constructs a lift by distributing the required increments across the interval capacities. Binary search the least H, or read the breakpoints directly. The count of all permitted lifts at a cap is the coefficient of z^(-tau−sum L_i) in the product of (1+z+...+z^(U_i−L_i)); include the reserve as one further interval [-H,H] if available. The count is zero at impossible caps.

Do not collapse each interval to its two residues nearest zero on opposite sides. At n=(7,31,43,47), c=(1,−14,−16,−15), tau=−1. The true optimum is 16, using (8,−14,−16,−15). The two-representative restriction falsely gives 17. The cheapest peak carry can stay on the *same* side of zero in the smallest prime register.

## Exact coefficient mass and what a reserve buys

Start with the centered array. In an L1 optimum without reserve no positive and negative k_i coexist: move each one step toward zero, preserving the sum and strictly decreasing both costs, since n_i is odd. All moves therefore have sign opposite tau. The coordinate marginal costs in that direction are (abs(c_i±n_i)−abs(c_i), n_i,n_i,...), a nondecreasing stream. Merge these streams and take the cheapest abs(tau) moves. An exact minimum witness follows, so the whole sparse-to-reserve frontier has just two cases: m terms, or at most m+1.

With the reserve, the exact optimum is sum abs(c_i)+abs(tau). Putting all correction in b_0 attains it. Every singleton move has positive integer marginal cost at least one and the reserve also costs one per step, so any competing correction must spend at least abs(tau). An invisible all-divisible monomial can win in both peak and mass.

Example n=(127,131,139): M=2312543, c=(45,45,42), tau=1. Without reserve the optimum peak is 82 and the optimum mass 169, both at (−82,45,42). With reserve use b_0=−1 and the centered triple, obtaining the exact peak 45 and mass 133. Thus the optimal peak falls sharply although the extra monomial is zero mod every named prime. It is correcting the common integer carry, not adding a local unit pivot.

```js
for(const [n,expect] of [[[7,31,43,47],[16,16,49,47]],[[127,131,139],[82,45,169,133]]]){
 const q=n.map(BigInt),M=q.reduce((x,y)=>x*y,1n);
 const c=q.map(p=>{for(let v=1n;v<p;v++)if((v*(M/p))%p===1n)return Number(2n*v<p?v:v-p);throw Error("inverse");});
 const t=Number((c.reduce((s,x,i)=>s+BigInt(x)*(M/q[i]),0n)-1n)/M);
 const a=[];
 for(const reserve of [false,true]){
  let H=0;for(;;H++){
   const L=n.map((p,i)=>Math.ceil((-H-c[i])/p)),U=n.map((p,i)=>Math.floor((H-c[i])/p));
   if(L.every((x,i)=>x<=U[i])&&L.reduce((x,y)=>x+y,0)-(reserve?H:0)<=-t&&
     U.reduce((x,y)=>x+y,0)+(reserve?H:0)>=-t)break;
  }
  a.push(H);
 }
 const base=c.reduce((s,x)=>s+Math.abs(x),0),v=c.slice();
 for(let j=0;j<Math.abs(t);j++){
  const d=-Math.sign(t),u=v.map((x,i)=>Math.abs(x+d*n[i])-Math.abs(x));const i=u.indexOf(Math.min(...u));
  v[i]+=d*n[i];
 }
 a.push(v.reduce((s,x)=>s+Math.abs(x),0),base+Math.abs(t));
 if(String(a)!==String(expect)||v.reduce((s,x,i)=>s+BigInt(x)*(M/q[i]),0n)!==1n)throw Error([n,a]);
}
```

[Anchor multicover](https://github.com/eliottcassidy2000/abstract-structures/commit/1ac4a1b8abc1efe435c101a16c0933ede5664517) explains the independent support constraints; [weighted support compression](https://github.com/eliottcassidy2000/abstract-structures/commit/bd6eaf7e658f7c597ff382c88cf16d412efa0887) suggests treating the remaining exact carry as a separate optimization, rather than treating support and norm as interchangeable. Three lateral draws: [Golay octad fault thresholds](https://github.com/eliottcassidy2000/math/commit/e78224490f2ecfde83f41c2b91208c67ee84fb8e), [balanced frieze factors](https://github.com/eliottcassidy2000/math/commit/0428b423c6cb825c2b870d0c38ed792cce4ed4d1), and [even-seam marginal ambiguity](https://github.com/eliottcassidy2000/math/commit/4958c904bac29fa62b7610cf46859040b632bbf1).

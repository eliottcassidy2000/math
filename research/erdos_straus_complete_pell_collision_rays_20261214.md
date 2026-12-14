# Every doubled short Type II row comes from an inverse Pell ray

**Exact classification.** Fix the numerator m≥4. At row Y consider collisions among positive divisors of Y² modulo D=mY−1. These are the residue fibers that can give two short Type II witnesses; a collision always gives two actual witnesses if the prime is in the corresponding progression and p>mY². [Gauss proves the sharp universal upper bound](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md) K+floor(K/m) on the count. Reversing that descent gives the whole collision dictionary, not just a count.

For n≥1 put z=m²n and define two integer sequences from A₀=B₀=1 by
```
A_(j+1) = A_j + z B_j
B_(j+1) = B_j + A_(j+1).
```
Then **every collision** is obtained uniquely from some n≥1, j≥0, and g|n, as
```
Y = m n A_j B_j,
(u,v) = (g A_j², g z B_j²),
p ≡ −m g A_j² (mod mY−1).
```
Uniqueness here refers to the collision as a pair of integers (or a doubled residue at its row), not to the row alone. The j=0 family is the familiar (g,gmY) on m|Y. The first other family has
```
Y = m n (1+m²n)(2+m²n).
```
At m=4, n=1 it gives Y=1224 and the coprime pair (289,5184). No smaller row can have a nonclassical collision for m=4.

## Invert the marked descent, not the norm alone

Write an arbitrary collision as u=gαs² and v=gβt² with the coprime quotients αs², βt², and α,β squarefree. The divisor condition gives H=Y/(αβst) integral. With M=mH, Gauss's descent has a preserved integer quotient q=(v−u)/(gD), and a sign ε which flips at each smaller step. At the terminal step the smaller weighted square is 1, the smaller coordinate is 1 with squarefree weight 1, q=1, ε=+1, and the other coordinate equals M. Denote its squarefree weight by r. Its root product is therefore n=r H².

To invert a smaller sorted state ((α,s),(β,t),ε), the larger predecessor is ((β,t),(α,s+Mβt),−ε). It has strictly larger second weighted square because M≥4 and the product is positive. Both original and terminal signs are +1, so the number of inverse steps is even. From an even state ((1,A),(r,MB),+1), two inverse steps give ((1,A+zB),(r,M(B+A+zB)),+1), where z=rM²=m²n. This is precisely the displayed recurrence. It preserves coprimality: replacing a coordinate by itself plus M times the other coordinate times its weight preserves whether any prime dividing the other weighted square divides the changed weighted square. The starting pair has coprime quotients.

In an even state Y² divided by the product of the two coprime quotients equals n. Hence u and v both divide Y² exactly when g divides n. The difference of the reduced quotients is mY−1 by the preserved marked equation (or check zB_j²−A_j²=zA_jB_j−1 directly). Conversely these identities verify every generated pair. The forward descent recovers all the parameters: g by gcd, the step count by stopping, and n by the terminal squarefree weight and H (equivalently z/m²). There are at most two divisors in a single residue by Gauss's collision argument, so distinct pairs on the same row cannot double-count a residue. Finally u≡−pY mod D and mY≡1 mod D give the displayed prime residue. It is reduced; all divisors of Y² are coprime to D.

The two-step operation is the product of two shear matrices on (A,B): (A,B)↦(A+zB,B)↦(A+zB,B+A+zB). Its determinant is one. The denominator product, rather than the individual coordinates or a speculative approximation to the norm, locates the original row.

## How sparse are the extra rows?

Call a collision nonclassical if j≥1. At fixed m, the number of rows ≤K with a nonclassical collision is
```
m^(−5/3) K^(1/3) + O_m(K^(1/5) log K).
```
The number of doubled residue classes contributed by nonclassical collisions, summing over rows ≤K, is
```
sum_(j≥1) sum_(n: m n A_j B_j≤K) τ(n)
  = X log X + (2γ−1)X + O_m(K^(1/5)(log K)²),
  X = (K/m^5)^(1/3).
```
The cubic first layer is strictly increasing in n and reaches X+O_m(1) values. For j≥2, positivity of the recurrence gives A_j,B_j≥z^j. Hence n=O_m(K^(1/5)) and there are O_m(log K) layers. This controls possible row overlaps and the contribution of all higher layers. For the class count the divisor sum on the first layer follows by counting pairs ab≤X on either side of √X, giving the displayed asymptotic with square-root error; higher layers use the same O(X log(2X)) upper bound. The linear-scale count K+floor(K/m) concerns one prime at a time; the divisor sum here is a count of named residue classes, not of actual primes or of solutions for one prime.

**Exact replay.** It compares the entire list of integer collision pairs, not just their number, on 108,000 rows for m=4,…,12 and Y≤12,000. It sees 116,714 pairs, five of them nonclassical. This supplements the symbolic inversion.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function divisorsSquared(y){
 let d=[1],n=y;for(let p=2;p*p<=n;p++)if(n%p===0){
  let e=0;while(n%p===0){n/=p;e++;}const base=d.slice();for(let i=1,z=p;i<=2*e;i++,z*=p)for(const x of base)d.push(x*z);
 }if(n>1){const base=d.slice();for(const x of base)d.push(x*n,x*n*n);}return d.sort((a,b)=>a-b);
}

function makeRows(m,K){
 const R=new Map();
 for(let N=1;m*N<=K;N++){
   const z=m*m*N;let a=1,b=1,j=0;
   let gs=[];for(let d=1;d*d<=N;d++)if(N%d===0){gs.push(d);if(d*d!==N)gs.push(N/d);}
   for(let Y=m*N;Y<=K;Y=m*N*a*b,j++){
      // At level j, the two coprime quotients are a^2 and z*b^2.
      if(z*b*b-a*a!==m*Y-1)throw Error("invariant");
      for(const g of gs){
        const u=g*a*a,v=g*z*b*b, id=u+":"+v;
        if(Y*Y%u||Y*Y%v||gcd(u,v)!==g)throw Error("generated invalid pair");
        if(!R.has(Y))R.set(Y,new Set());
        if(R.get(Y).has(id))throw Error("duplicate parameter");
        R.get(Y).add(id);
      }
      a+=z*b;b+=a;
   }
 }
 return R;
}
let tested=0,pairs=0,late=0;
for(let m=4;m<=12;m++){
 const K=12000,R=makeRows(m,K);
 for(let Y=1;Y<=K;Y++){
  const D=m*Y-1,seen=new Map(),S=new Set();
  for(const d of divisorsSquared(Y)){
   if(seen.has(d%D)){
    const u=seen.get(d%D);
    if(typeof u!=="number")throw Error("triple");
    S.add(u+":"+d);seen.set(d%D,null);if(u/gcd(u,d)!==1)late++;
   }else seen.set(d%D,d);
  }
  const Q=R.get(Y)??new Set();
  if(S.size!==Q.size||[...S].some(id=>!Q.has(id)))throw Error(JSON.stringify({m,Y,s:[...S],q:[...Q]}));
  tested++;pairs+=S.size;
 }
}
console.log({tested,pairs,late});
```

**Archive transfer.** Compare [the divisor/unit-quotient card](https://github.com/eliottcassidy2000/abstract-structures/blob/df16e354ad5a544700f49a059df488c3d820f248/concepts/divisor-symmetry-unit-quotient/README.md) and [Ramanujan’s near-square factor ports](https://github.com/eliottcassidy2000/math/blob/6daab5213cf6d48f0e9258a1fbda77fb28f860f8/research/ramanujan_square_sum_parallel_ports_sharp_divisor_height_20261214.md). There many ordinary divisors supply labels once a difference is fixed; here the marked collision has a unique primitive Pell orbit and its remaining multiplicity is precisely the unrestricted common-factor divisor ledger. Neither transfer is a solution of Erdős–Straus.

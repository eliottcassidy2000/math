# Quadratic height for universal induced square-sum one-subdivision

Every simple graph on n named vertices has an induced one-subdivision with distinct positive integer labels **less than 576 n²**. In its label graph two vertices are adjacent exactly when their sum is a perfect square. One common label bank works for *all* graphs on the named vertices: retain the appropriate private edge labels. This improves the archived [quartic height bound](https://github.com/eliottcassidy2000/math/blob/3f9fcd8bcd5e3b0850881ac11f753aaee2b9db85/05-knowledge/results/induced_square_pair_extension_20261019/SCALED_PAIR_EXTENSION_AND_TWO_DEGENERATE.md) for this special family; it does not improve the arbitrary frozen-seed extension or claim a height bound for general two-degenerate graphs. The exponent two is optimal: the subdivided complete graph has n(n+1)/2 distinct labels.

## A prime modulus isolates the two roots

The [atlas two-contact insertion](https://github.com/eliottcassidy2000/abstract-structures/commit/6bbdf8febb3ee427b36742aed6d9fb932a7cf5f3) keeps the two requested contacts while guarding other vertices. Here the initial part can be chosen freely. Rather than making the *difference* between the prescribed roots tiny compared with their center, take a prime center and use the fact that a nonzero square modulo a prime has just two roots.

Take a prime p with 12n < p < 24n using [Bertrand’s postulate (Erdős’s proof)](https://www.renyi.hu/~p_erdos/1932-01.pdf#page=1). For 1 ≤ i < j ≤ n, d=j−i, use
```
A_i  = 12pi + 9
B_ij = (p−3d)² − A_i
     = p² − 6p(i+j) + 9d² − 9.
```
Then B_ij+A_i=(p−3d)² and B_ij+A_j=(p+3d)².

* All A-labels are 1 modulo 4, and no two of them have square sum. All B-labels are p² modulo 3, and no two of them have square sum, since p is not 3. The two families are disjoint because every B is 0 or 3 modulo 4.
* All B-labels are positive: p−6(i+j)>0 and 9d²−9≥0. They are below p² since d<i+j and 9d<6p. All A-labels are also below p² because p(p−12n)>9.
* If B_ij=B_uv, reduce modulo p to see (j−i)²=(v−u)² modulo p. Both gaps are positive and less than n, so their difference or sum cannot be a nonzero multiple of p. Equal gaps give equal sums i+j=u+v, hence the same pair.
* For any h, a hypothetical square sum is s²=p²+6p(2h−i−j)+9d². Its nonnegative root is strictly between 3d and 2p−3d: the lower inequality uses p+6(2h−i−j)>0, the upper uses p>2(2h−i−j)+4d (the right side is at most 6(n−1)). Reduction modulo p gives s≡±3d. The strict interval between the neighboring representatives contains exactly p−3d and p+3d. Those give only h=i and h=j.

## Incidence dictionary and exact replay

The cross-adjacency block is literally the unsigned vertex–edge incidence matrix C of the chosen graph, with the original indices retained. Its Gram matrix CCᵀ is D+A, the degree matrix plus original adjacency. Thus this square-sum subgraph stores the entire support graph rather than only its density or spectrum. For an edge-free bank, a row still identifies its isolated original vertex. This bridge realizes the **subdivision** of Clebsch, Gewirtz, or any other support, not an induced copy of the original graph itself, and carries no order bound for Erdős #151. A worst-case bank through 56 originals holds 1,596 labels at p=673, with maximum 452,265.

```js
function prime(p){if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;}
function build(n){
 let p=12*n+1;while(!prime(p))p++;
 if(!(12*n<p&&p<24*n))throw Error("prime interval");
 const out=Array.from({length:n},(_,i)=>[12*p*(i+1)+9,-1,-1]);
 for(let i=1;i<=n;i++)for(let j=i+1;j<=n;j++)
   out.push([(p-3*(j-i))**2-12*p*i-9,i-1,j-1]);
 return {p,out};
}
let checks=0,fixture;
for(const n of [...Array.from({length:30},(_,i)=>i+1),40,56]){
 const {p,out}=build(n),seen=new Set();
 for(let b=0;b<out.length;b++){
  const [v,i,j]=out[b];
  if(!(v>0&&v<p*p&&!seen.has(v)))throw Error("labels");
  seen.add(v);
  for(let a=0;a<b;a++){
   const total=v+out[a][0],r=Math.floor(Math.sqrt(total));
   if((r*r===total)!==(a===i||a===j))throw Error(JSON.stringify({n,a,b,total}));
   checks++;
  }
 }
 if(n===56)fixture={p,labels:out.length,max:Math.max(...seen)};
}

if(checks!==2320608||JSON.stringify(fixture)!=='{"p":673,"labels":1596,"max":452265}')throw Error("fixture");
console.log({checks,fixture});
```

# Exact score stays W[1]-hard with a compressed, purely dyadic alphabet

For every fixed positive integer g there is a parsimonious reduction from multicolored k-Clique to the compact exact-score slice of actual cap-one lifts, with an eligible star forest and at most **ceil(k/g)+4 distinct sizes**. All physical sizes are powers of two; more precisely they are consecutive powers of one common dyadic radix B. The output size is f_g(k) N^{O(g)}, where N bounds the source order. At g=1 this improves the [3k+7-size reduction](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/research/erdos600_exact_score_fiber_alphabet_w1_hard_linear_clique_reduction_20261214.md) to k+4. The [Clique exponent lower bound](https://www.sciencedirect.com/science/article/pii/S0022000006000675) still rules out a sublinear exponent in the alphabet parameter under its hypothesis. Larger fixed g buys a smaller alphabet, not a uniform reduction with a k-dependent grouping factor and fixed output exponent.

## Bundle a fixed number of colors in one physical size

Start with the candidate signs and the signed linear registers in the prior reduction. Each color owns its incidence-count, first-moment and second-moment registers. Assign the three global registers (total vertex deficit, color signature and pair signature) to the first color as well. This retains the same semantics: carry-free vertex choice, variance zero at each marked endpoint, then one edge per color pair.

Partition the k colors into blocks of at most g colors. For any block list its rows as a_j·x=T_j in sequence and set L_j=1+2(Σ_i |a_ji|+|T_j|). Replace the block by one row whose coefficients and target are the sum of the original rows weighted by 1,L₁,L₁L₂,… . A packed discrepancy of zero first implies its first component is zero modulo L₁, and its magnitude is less than L₁. Divide and repeat. Thus packing is exact for the entire ternary box, not just for intended solutions. All coefficients remain nonnegative, and their magnitudes are f_g(k)N^{O(g)} since there are at most 3g+3 factors, each f(k)N^{O(1)}. These are **actual repeated leaf counts**, so this polynomial exponent matters. The [marked carry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) motivates the two separate bounds: one prevents arithmetic carry, the other limits physical multiplicity. Let the resulting row count be d=ceil(k/g), and let A be the sum of its coefficients.

## Realize the packed registers with exact dyadic sizes

Let M be the candidate count and Q=M−k−binom(k,2) its forced signed total; if M is smaller than the required deficit, return a fixed NO instance. Choose a power of two B exceeding 100(1+M+A+R+Σ_i|T_i|), where R=A+Q≥0. For candidate j give a center of size B^(d+1) one private leaf of size B^i per unit of its coefficient in packed row i. Each star edge gets its own size-one page. Also create R disjoint stars with center size B^(d+2), two leaves of size B^(d+3), and individual size-one pages.

Use the target
```
(A + 2Σ_i T_i − 2R)
 + Σ_i B^i T_i + A B^(d+1) − 2R B^(d+2) + 2R B^(d+3).
```
The actual center–ordinary-leaf weighted degrees are respectively the row combination of B^i+1 and B^(d+1)+1. For reservoir stars they are 2 B^(d+3)+2 and B^(d+2)+1. The three top digits force ordinary leaves to +1, reservoir leaves to −1, and reservoir centers to +1. Middle digits enforce the packed rows. In the unit coefficient, the ordinary center page marks contribute Σ_i T_i, the ordinary edge products contribute another Σ_i T_i, ordinary leaves contribute A, and each reservoir has zero total linear unit charge and quadratic charge −2. Thus the unit term is as prescribed and total balance is A+Q−R=0. Digit extraction is valid before forcing anything because all raw discrepancies fit strictly inside B. These observations give a bijection with the source cliques, not just equivalence of existence.

Every base edge has exactly one private page; all nontrivial fibers remain nonempty after unit resizing, and a base page fiber of size at least two grows by at most one. Thus every ternary move is physically legal at the next cap. The number of sizes is at most d+4, including size-one pages. The graph representation has polynomial binary bit length in the stated bound and is not expanded.

For each fixed g this retains the W[1]-hardness and the exponent obstruction; regrouping g with k would raise the exponent of the physical output size, even though the binary arithmetic alone could fit into one digit. This is a compact exact-score result, not an unrestricted Erdős #600 gap result.

## Replay of the packing and physical-score identity

All sign vectors for all 16 two-color inputs with two vertices per color were tested for g=1 and g=2. After top digits force the auxiliary signs, the literal gain agrees with the original equations and the number of target moves is the number of edges of the input. The top-digit force itself is the carry bound above.

```javascript
function check(mask,g){
 const V=4,k=2, candidates=Array.from({length:4},(_,j)=>[j]);
 for(let a=0;a<2;a++)for(let b=2;b<4;b++)if(mask>>(2*a+b-2)&1)candidates.push([a,b]);
 const M=candidates.length,N=2, rows=[], targets=[];
 const add=(f,t)=>{rows.push(candidates.map(f));targets.push(BigInt(t));};
 const power=(x,j)=>x**j;
 add(E=>E.length===1?1:0,k);
 add(E=>E.length===1?(k+1)**(E[0]>>1):0,k+2);
 for(let c=0;c<k;c++){
  add(E=>E.length===2?1:0,k-1);
  for(let j=1;j<=2;j++)add(E=>E.length===1?
    (E[0]>>1)===c?(k-1)*(power(N,j)-power(E[0]%2+1,j)):0:power(E[c]%2+1,j),(k-1)*power(N,j));
 }
 add(E=>E.length===2?1:0,1);
 const d=rows.length;
 const groups=[[0,1,2,3,4,d-1],[5,6,7]];
 const block=[];
 for(let i=0;i<k;i+=g)block.push(groups.slice(i,i+g).flat());
 const Q=BigInt(M-3), W=[], T=[];
 for(const J of block){
  const v=Array(M).fill(0n);let t=0n,P=1n;
  for(const j of J){
   const r=rows[j].map(BigInt),sum=r.reduce((a,b)=>a+b,0n);
   r.forEach((x,i)=>v[i]+=P*x);
   t+=P*(sum-targets[j]);
   P*=2n*(sum+targets[j])+1n;
  }
  W.push(v); T.push(t);
 }
 const A=W.flat().reduce((a,b)=>a+b,0n),R=A+Q;
 const d1=BigInt(W.length);
 let B=2n;while(B<=100n*(1n+BigInt(M)+A+R+T.reduce((a,b)=>a+(b<0n?-b:b),0n)))B*=2n;
 const Ts=T.reduce((a,b)=>a+b,0n);
 const target=A+2n*Ts-2n*R+T.reduce((a,v,i)=>a+v*B**BigInt(i+1),0n)+A*B**(d1+1n)-2n*R*B**(d1+2n)+2n*R*B**(d1+3n);
 let num=0, total=3**M;
 for(let z=0;z<total;z++){
  let y=z; const x=[];
  for(let i=0;i<M;i++){x.push(BigInt(y%3-1));y=Math.floor(y/3);}
  const expect=rows.every((r,j)=>r.reduce((s,v,i)=>s+BigInt(v)*(1n-x[i]),0n)===targets[j]);
  const S=W.map(r=>r.reduce((a,b,i)=>a+b*x[i],0n));
  const score=S.reduce((a,v,i)=>a+v*(B**BigInt(i+1)+2n),0n)+A+ A*B**(d1+1n)+R*(2n*B**(d1+3n)-2n*B**(d1+2n)-2n);
  if(expect!==(score===target))throw Error("score mismatch");
  if(expect&&x.reduce((a,b)=>a+b,0n)!==Q)throw Error("balance");
  num+=Number(expect);
 }
 if(num!==mask.toString(2).replaceAll("0","").length)throw Error("count");
}
for(let i=0;i<16;i++)for(const g of [1,2])check(i,g);
```

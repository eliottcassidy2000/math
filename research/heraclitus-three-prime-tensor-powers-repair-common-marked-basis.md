# Three-prime marked bases can fail at one scale and exist in every higher tensor power

In a finite marked-column system spanning a lattice L, a common zero-loss basis at named primes means one set of columns is a basis of L/pL at every one of those primes. This is a classical test suggested by the [original Project 13 matrix condition](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M32461.lean#L45-L56): the actual clause bounds losses along **one named sequence** across primes, rather than rechoosing an order at every prime. In the [unchanged pinned reading-edition head](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/b6040c98eccabf26088d5d03974e504d9521325a/Edition/P/Auxiliary/G/GlobalArithmeticModelStructure.lean#L46-L54), this is `matrixCondition`. Zero loss at a finite subset of primes is a test, not the full transport-entropy bound or the unpublished definition.

## One failed object; every tensor power from two onward works

Use four integral columns, with a_00,a_01,a_10,a_11 respectively

    (1,0), (15,−14), (10,−9), (6,−5).

They generate Z²: determinants 14 and 9 already have coprime absolute values. Modulo 2,3,5 the column indexed by (u,v) is the coordinate vector at index u,v,u⊕v, respectively, with indices zero and one. Thus a pair is a common basis exactly when both coordinates and their XOR differ. If both coordinates differ then their XOR agrees, so no pair works at all three primes. Any two of the three primes do have a common pair. This is a named finite instance of the obstruction in the [shared-order three-vector test](https://github.com/eliottcassidy2000/abstract-structures/blob/b54a7840ff83fc86fb214ba55d51213ac0b926fc/research/marked-arithmetic-hypergraph-shared-order-prime-weights.md), but it has a different tensor behavior.

In tensor order n, label the product columns by (x,y)∈F₂ⁿ×F₂ⁿ. Over the three prime fields their named coordinate indices are x, y, x+y, respectively. Choose y=T x for a binary linear T such that T and I+T are both invertible. The 2^n selected product columns then reduce to three different permutations of the standard basis, giving one common marked basis.

Such T exists for **every n≥2**: use the two-bit block (x₀,x₁)↦(x₁,x₀+x₁) and the three-bit block (x₀,x₁,x₂)↦(x₂,x₀+x₂,x₁). Both blocks and their sums with the identity are invertible. Every n≥2 is a sum of twos and threes, so one can build the large witness recursively from those two blocks. At order two the explicit shared basis is

    a_00⊗a_00,   a_01⊗a_11,   a_10⊗a_01,   a_11⊗a_10.

This achieves zero loss only at the three stated primes, not globally. Its absolute determinant is 5161=13·397. The exhaustive square check found eight three-prime bases; their minimum determinant is 5161 and the minimum nonzero determinant over all square column bases is 256. Thus the tensor repair does not provide a unimodular basis or remove the real height cost.

## Why precisely two primes cannot exhibit this full-rank rescue

For a matrix A with labeled columns E, let c(A) be the maximum size of a subset independent at both p and q. [Edmonds' matroid intersection theorem](https://www.sciencedirect.com/science/article/pii/S0167506008708173) gives c(A)=min_S[r_p(S)+r_q(E∖S)]. Suppose the full column lattices of A and B both have rank r_A and r_B after reduction in their own bases. For any product subset I independent at both primes, partition its elements according to whether their A-label lies in S. The first part has size at most r_p(S)r_B, using independence at p, and the second at most r_q(E∖S)r_B, using independence at q. Consequently

    c(A⊗B) ≤ min(c(A) r_B, c(B) r_A).

Products of common independent sets give the complementary lower bound c(A)c(B). In particular a full common basis of a tensor product at two primes exists if and only if both factors already have full common bases. The three-prime construction above shows exactly where this conclusion can fail. More generally a full common product basis at any number of primes yields a fractional common base of each factor: count the selected pairs on each factor label and divide by the opposite rank. The row-space bound at each prime supplies all corresponding rank inequalities. Our four-label example has a fractional solution (half a unit on each label) but no integer one at the base scale; higher tensor powers synchronize the three projections.

This is an integral, named-coefficient analogue of a recursive lift, not a claim that a pairwise overlap graph or unmarked tensor ranks see the obstruction. It isolates a change of behavior under tensor powers that a proposed global comparison should be able to express. It does not establish the Lean model's global prime-weighted inequality or recover Alpöge's definition.

## Exact replay

```js
const A=[[1,0],[15,-14],[10,-9],[6,-5]],p=[2,3,5],mod=(v,p)=>(v%p+p)%p;
const B=A.flatMap(a=>A.map(b=>a.flatMap(i=>b.map(j=>i*j))));
function det(L){let z=0;function go(i,J,s,v){if(i===4){z+=s*v;return;}for(let j=0;j<4;j++)if(!J.includes(j))go(i+1,[...J,j],s*((J.filter(x=>x>j).length)&1?-1:1),v*L[i][j]);}go(0,[],1,1);return Math.abs(z);}
let nonzero=0,safe=0,min=Infinity,safeMin=Infinity;
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)for(let k=j+1;k<16;k++)for(let l=k+1;l<16;l++){const d=det([B[i],B[j],B[k],B[l]]);if(!d)continue;nonzero++;min=Math.min(min,d);if(p.every(q=>d%q)){safe++;safeMin=Math.min(safeMin,d);}}
if([nonzero,safe,min,safeMin].join()!=="1280,8,256,5161")throw Error("square");
function T(x){const y=[];let j=0;if(x.length%2){y.push(x[2],x[0]^x[2],x[1]);j=3;}for(;j<x.length;j+=2)y.push(x[j+1],x[j]^x[j+1]);return y;}
for(let n=2;n<=12;n++){const seen=[new Set(),new Set(),new Set()];for(let h=0;h<1<<n;h++){const x=Array.from({length:n},(_,j)=>h>>j&1),y=T(x);for(let q=0;q<3;q++){let mask=0;for(let j=0;j<n;j++){const col=A[2*x[j]+y[j]],bit=mod(col[1],p[q]);if(bit!==[x[j],y[j],x[j]^y[j]][q]||mod(col[0],p[q])!==1-bit)throw Error("CRT");mask|=bit<<j;}seen[q].add(mask);}}if(seen.some(s=>s.size!==1<<n))throw Error("basis");}
console.log({nonzero,safe,min,safeMin,tensorOrders:"2..12"});
```

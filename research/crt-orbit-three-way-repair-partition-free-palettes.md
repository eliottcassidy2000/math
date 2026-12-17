# Three-way orbit repairs are partition-free colorings

Extend the [pair-conflict coloring law for orbit-selective repair](https://github.com/eliottcassidy2000/math/blob/6b2cbea10575b414a084577f1dc70af7edec1946/research/ramanujan-joined-crt-complement-repair-conflict-coloring.md) to primes occurring on at most three torsion summands. A bank of k binary orbit-selective probes gives one nonzero column in {0,1}^k per summand. A prime support must get linearly independent columns over that prime field. This is exactly the generation test: a nonzero quotient of a finite abelian group has a nonzero reduction at some prime. Unit changes of the marked cyclic generators do not change any of the prime ranks.

Write binary columns as subsets. All co-support pairs must differ. On a triple with distinct nonzero labels, the remaining obstruction depends on the prime:
- At **any odd prime**, the only dependence is that one label is the disjoint union of the other two.
- At **2**, the only dependence is XOR zero. Besides the odd-prime obstruction, this forbids three labels with pairwise regions of shared membership and no single or triple membership, such as 110, 101, 011. Those columns have determinant −2, so they are fine at every odd prime.

For a proof at odd primes, express the third vector as αa+βb in terms of the first two. If both exclusive regions of a,b are nonempty, nontriviality forces α=β=1. Since 2 is neither 0 nor 1, their overlap must be empty, and the third label is their union. If, say, a is a proper subset of b, the b-only region forces β=1; then α+1 is either 0 or 1 on a, and α≠0 forces α=−1. The third label is b minus a. These exhaust the possibilities. At 2 the coefficient of each vector in any nontrivial dependence must be 1 because every pair is already independent.

## Exact complete-triple palette and costs

For a complete triple-conflict profile with distinct **odd** primes for all triples of t≥3 orbits, the minimum k is exactly the least k for which a partition-free family of nonempty subsets of [k] has size at least t. Every such profile is realized as *abstract* torsion orders: assign an odd prime to each triple and multiply the incident primes at each vertex. Distinctness across all labels follows from pair co-occurrence. This does not assert that the abstract orders come from a single physical CRT clock.

The extremal source is [Frankl–Kupavskii, Partition-free families of sets](https://arxiv.org/html/1706.00215), Theorems 1–2 in the arXiv version. They give the maximum sum of binom(k,j) from j=m+1 to 2m+1 for k=3m+1 (Kleitman's theorem), and for the other two residue classes with m≥6 in that version. The attaining layers have largest size 2m+1, less than the sum of any two admitted sizes. In particular k=4 supports **ten** labels (all 2- and 3-subsets), and k=7 supports 91 (all 3-, 4-, and 5-subsets). For large k the odd palette has size 2^k−Θ(2^(H(1/3)k)/√k), where H is binary entropy. This follows from the binomial tail ratios and Stirling's formula. By contrast, the abstract requirement that **every** triple be independent over F₂ has capacity 2^(k−1): if A contains a, then A and A+a are disjoint, and the set of columns with first coordinate one attains the bound. One prime 2 cannot itself generate a complete family of distinct triple conflicts; the latter is an alphabet comparison, not a realization claim.

## If the global complement is compulsory

With a compulsory first row of ones, the exact answer is 1+ceil(log₂ χ(G)), where G is the co-support graph (no torsion is handled separately). After the first row the available words include zero. Three distinct binary vertices are affinely independent over **every** field: on a coordinate where two vertices differ, a point of their affine line can only be binary at parameters 0 and 1. Thus the remaining words need only properly color G. In particular the obligatory global read is not always economical: for nine or ten complete odd triple conflicts it needs five total reads, whereas four suitably chosen local probes suffice. This is a cost of insisting on the global observation, not a claim that more data damages a fixed bank.

## Small exact replay

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function dep(A,p,k){
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)if(a||b||c){
  if(Array.from({length:k},(_,i)=>i).every(i=>(a*(A[0]>>i&1)+b*(A[1]>>i&1)+c*(A[2]>>i&1))%p===0))return true;
 }
 return false;
}
function union(A){return [0,1,2].some(i=>{const b=A[(i+1)%3],c=A[(i+2)%3];return !(b&c)&&(b|c)===A[i];});}
for(let a=1;a<16;a++)for(let b=a+1;b<16;b++)for(let c=b+1;c<16;c++){
 const A=[a,b,c];
 if([3,5].some(p=>dep(A,p,4)!==union(A)))throw Error("odd criterion");
 if(dep(A,2,4)!==((a^b^c)===0))throw Error("dyadic criterion");
 if([2,3,5].some(p=>dep(A.map(x=>x|16),p,5)))throw Error("global row");
}
const T=[];for(let a=1;a<16;a++)for(let b=a+1;b<16;b++)if(!(a&b))T.push((1<<a)|(1<<b)|(1<<(a|b)));
let best=0,count=0;
for(let S=0;S<65536;S+=2){
 const n=pop(S);if(n<best||T.some(t=>(S&t)===t))continue;
 if(n>best){best=n;count=0;}count++;
}
if(best!==10||count!==1)throw Error("small palette");

```

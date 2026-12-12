# Exact first-parity affine probe budgets with the initial parity held fixed

Let m be a multiple of four and write b₀=m/4 mod 2. On the slice with known initial parity P₀=b, consider learning the first Rule 30 parity P₁ using arbitrary binary affine reads (each read may use nonlocal XOR). For m≥8 the exact additional budgets are:

| Known initial parity | Force P₁=b₀ on some transcript | Force P₁=1−b₀ on some transcript | Compute P₁ for every input, adaptive | Compute P₁ for every input, fixed |
|---|---:|---:|---:|---:|
| b=b₀ | m/2−2 | m/2−1 | m/2−1 | m−4 |
| b≠b₀ | m/2−1 | m/2−1 | m/2−1 | m−3 |

For m=4 the b=b₀=1 slice is identically P₁=1, so learning it is free and forcing zero is impossible. This complements [Euler's unconditional sharp threshold](https://github.com/eliottcassidy2000/math/blob/1cf689028211c34e4edab7ae5efb315bc8a33f67/05-knowledge/results/euler_rule30_affine_reads_exact_first_round_threshold_20261212.md), where the least forcing cost is m/2−1. Without initial conditioning, computing P₁ on every input takes exactly m/2 adaptive reads or m−2 fixed reads.

## The extra radical direction on the parity slice

Write q=P₁=Σ x_i+Σ x_i x_(i+1) over F₂, with polar form B the adjacency of the cycle. Its radical R consists of words constant on each of the two alternating site classes. It has dimension two, lies in the zero-parity direction S, and q vanishes on R.

The word a=(0011) repeated satisfies B(x,a)=P₀(x) and q(a)=b₀. Thus S=a^perp, and the radical of B restricted to S is R+〈a〉, of dimension three; the restricted rank is m−4. On the slice b, translation by a toggles q by b+b₀. This is the difference between the two rows of the table: on the matching slice the affine derivative vanishes on the whole radical, while on the other slice exactly one radical direction has nonzero derivative.

A constant affine flat has isotropic direction contained in the kernel of the derivative on the radical. A largest isotropic subspace on S has dimension m/2+1, and contains its radical. If b≠b₀, this dimension is unattainable for a constant flat because it includes a; dimension m/2 is the maximum. If b=b₀, a maximal constant flat exists: choose a maximal isotropic direction L in S and solve B(x,w)=q(w) for all w in L, which is consistent because q vanishes on the global radical. Its equation at a puts x on the matching slice.

## Which output can be forced first?

On a quadratic space with trivial radical derivative, partition the affine slice by translates of a maximal isotropic direction. One coset has constant sign and the other cosets have zero signed sum. Consequently all maximal constant flats, even from different directions, have the same output value; it is fixed by the sign of the whole quadratic sum.

Euler's unconditioned maximal flat of alternating even sites gives constant value b₀, so the unconditioned sign is (−1)^b₀. The mismatching initial slice is balanced by translation by a. Thus the matching slice has the same sign and its maximal flats only force b₀. For m≥8 the matching slice has positive polar rank, so inputs of the other color exist; intersect any maximal isotropic direction through such a point with the kernel of the remaining nonzero linear derivative to obtain a flat of dimension m/2. In the mismatching slice, through either color the corresponding derivative is nonzero on a, so its kernel likewise furnishes a flat of dimension m/2. Affine equations defining these flats are legal parity queries.

In particular the mismatching slice is exactly fair and the matching slice has
\[
 \Pr(P_1=b_0\mid P_0=b_0)=1/2+2^{1-m/2}.
\]

## Worst-case learning, rather than one fortunate branch

On an affine space of polar rank 2h, put a quadratic into h symplectic pairs plus an affine term. Read the first coordinate of each pair. The whole remaining polynomial is affine, so one final XOR suffices. The forcing lower bound for at least one of the two colors proves that h+1 is necessary in the nonconstant cases above. For fixed reads, their common kernel must consist of translation invariances of the quadratic, hence must lie in the polar radical and kill the affine derivative there. Conversely querying a basis of the quotient by this invariance space suffices. This gives the fixed column.

Literal replay checks the radical shift identity and full conditional distributions on 1,118,480 labeled inputs across m=4,8,12,16,20. This concerns a random cyclic seam, not the isolated-seed center.

```js
function replay(){
 let positions=0,result=[];
 for(let m=4;m<=20;m+=4){
 const N=1<<m, par=new Uint8Array(N);for(let x=1;x<N;x++)par[x]=par[x>>1]^(x&1);
 const A=[[0,0],[0,0]],z=Array.from({length:m},(_,j)=>j%4>=2?1<<j:0).reduce((a,b)=>a|b,0),b=m/4&1;
 const P=x=>par[x]^par[x&(((x<<1)&(N-1))|(x>>(m-1)))];
 for(let x=0;x<N;x++){if((P(x)^P(x^z))!==(b^par[x]))throw Error("radical shift");A[par[x]][P(x)]++;positions++;}
 if(A[1-b][0]!==A[1-b][1]||A[b][b]-A[b][1-b]!==2**(m/2+1))throw Error("slice sum");
 result.push({m,A});
 }
 return {positions,result};
}
console.log(replay());
```

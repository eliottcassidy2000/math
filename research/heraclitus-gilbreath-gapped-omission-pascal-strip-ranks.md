# Gapped omission coefficients split into independent Pascal strip ranks

This extends the [path-incidence rank](https://github.com/eliottcassidy2000/math/blob/7388a9ae3c01f0b00f861115708ae0b982a49a0c/research/heraclitus-gilbreath-fixed-order-omission-coefficient-rank-path.md) and [Weil's contiguous-rank formulas](https://github.com/eliottcassidy2000/math/blob/f5c75235f55828ab017247e6130168a46b745a14/research/weil-gilbreath-omission-rank-closed-heavy-and-dyadic.md). The physical coordinates matter, not just the number of sites available for deletion.

Let the parity input have positions 0 through N with fixed endpoints. Only the sites A=(a_0<...<a_{q-1}) can be omitted. For fixed order m, let c(M) be the ANF coefficient vector on input coordinates for an m-set M of allowed sites, as in [Cauchy's transposed Pascal theorem](https://github.com/eliottcassidy2000/math/blob/477f258eafd85c4ea0170b9d96a792a446da41e2/research/cauchy-gilbreath-omission-parity-transposed-pascal-theorem.md). Put S=N-m and use K(u,v)=1 for nonnegative disjoint-bit u,v, zero otherwise.

**Strip theorem.** For gap j=(a_j,a_{j+1}) form a matrix B_j on edge coordinates i=a_j,...,a_{j+1}-1. Its rows are indexed by the feasible numbers l of other selected marks to the left of a_j:
```
max(0,m-1-(q-j-2)) <= l <= min(j,m-1)
r=m-1-l
B_j[l,i]=K(i-r,S-i+r).
```
The rank of all exchange differences is exactly the sum of the ranks of B_j. The rank of all c(M) adds one iff a single base c(M0) does not belong to that difference space. This last test has an explicit form: the base must be even, and its unique path-edge primitive (prefix sums of its vertex coordinates) must vanish outside the strips and belong to each strip row space.

**Proof.** The graph of m-subsets of allowed sites with nearest-allowed-site exchanges is connected. Exchange a selected a for b across one gap, with l other marks to the left and r to the right. Outside [a,b], the left/right counts agree. At internal vertex i the difference is K(i-r,N-i-l-1)+K(i-r-1,N-i-l)=K(i-r,N-i-l) by Pascal. At a it is K(a-r,N-a-l-1) and at b it is K(b-r-1,N-b-l), by the same recurrence allowing negative arguments. Thus this difference is exactly the vertex boundary of the indicated edge row of B_j. Each l is realized by choosing arbitrary sets of the prescribed sizes on both sides. Distinct strips have disjoint edge support, even though the vertex supports can share an endpoint. The path boundary map is injective, which proves the direct sum and the primitive criterion.

**Dyadic S.** Every strip row is the indicator of the intersection of the strip with {r,r+S}. Two hits give an edge joining those two positions; one hit marks a singleton. On the graph of *strip positions*, the rank is the number of vertices minus the number of components containing no singleton, including isolated unmarked vertices as components. Indeed the two-hit vectors span the even subspace in each component, and any singleton fills its one missing dimension. The graph is a disjoint union of chains in residue classes modulo S. In a strip of length at most S, the rank is just the number of hit positions. In fact, every strip in this model has length at most N−q≤N−m=S: a gap of length g leaves g−1 unavailable interior sites, and there are only N−1−q of those. Thus the two-position case belongs to the more general strip-matrix model, not this omission model. [Neményi's interval closure](https://github.com/eliottcassidy2000/math/blob/f237ea299a5b1e6a0690496b9db5ce04ea360a42/research/nemenyi-gilbreath-dyadic-gapped-omission-interval-closure.md) gives that simplification and the explicit base test.

At N=20, m=4 and seven allowed sites, choosing {4,5,6,7,8,9,10} gives rank **1**; choosing {1,2,3,4,5,18,19} gives rank **5**. Both have S=16. Same ambient address space and same deletion count, different coefficient rank. This is a direct-sum statement about the parity-observation tensor. It does not recover integer overflow or imply anything about whether a prime tape realizes it.

The following literal transposed-coefficient calculation checks every permitted-site pattern and every order for 2<=N<=10, 5,119 cases. Run the body in a function:
```js
const K=(a,b)=> +(a>=0&&b>=0&&!(a&b));
const rank=xs=>{let p=new Map;for(let v of xs){while(v){let n=v.toString(2).length;if(p.has(n))v^=p.get(n);else{p.set(n,v);break}}}return p.size};
function coeff(N,A){let m=A.length,S=N-m,v=0n;for(let i=0;i<=N;i++){let l=A.filter(q=>q<i).length,r=A.filter(q=>q>i).length;if(K(i-r,N-i-l))v|=1n<<BigInt(i)}return v}
function calc(N,A,m){let S=N-m,B=[],contrib=[];for(let j=0;j+1<A.length;j++){
 let a=A[j],b=A[j+1],V=[];for(let l=Math.max(0,m-1-(A.length-j-2));l<=Math.min(j,m-1);l++){
 let r=m-1-l,w=0n;for(let i=a;i<b;i++)if(K(i-r,S-i+r))w|=1n<<BigInt(i);
 V.push(w);B.push(w^(w<<1n))
 }contrib.push(rank(V));
 }return [rank([...B,coeff(N,A.slice(0,m))]),contrib,rank(B)]}
let counts=0;for(let N=2;N<=10;N++)for(let opts=0;opts<(1<<(N-1));opts++){
 let A=[];for(let j=1;j<N;j++)if(opts>>(j-1)&1)A.push(j);
 let X=Array.from({length:A.length+1},()=>[]);for(let t=0;t<(1<<A.length);t++){let M=A.filter((_,j)=>t>>j&1);X[M.length].push(coeff(N,M))}
 for(let m=0;m<=A.length;m++){if(calc(N,A,m)[0]!==rank(X[m]))throw Error(JSON.stringify({N,A,m}));counts++}
}
return {counts,calc,rank,coeff};
```

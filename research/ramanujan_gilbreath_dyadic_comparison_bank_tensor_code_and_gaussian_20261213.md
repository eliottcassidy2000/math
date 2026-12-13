# The dyadic no-carry comparison bank is a tensor code

A next-bit [sign certificate](https://github.com/eliottcassidy2000/math/blob/13b56928ffe2a0d6a1ac3cdddaf9809e5eb81158/research/gilbreath-staircase-sign-precision-and-first-wall-slack.md) requires one comparison mark at each odd cell in the no-carry backward support. Here we identify the entire family of possible banks at any dyadic depth, not just the size of the support. The wall trace, the full comparison bank, and the actual comparison values are different objects.

## Exact tensor structure

Let the apex depth be d, let p be the top parity of length d+1, and let q=Δp be its first binary difference of length d, with Δ=1+shift. Record the first-row-and-below cells that can carry a sign mark for the second apex bit:
```
C_d(q)_(s,j) = (Δ^(d−s−1) q)_j,     0≤s<d, j a binary submask of s.
```
The index s is distance below the apex. These are the parity bits determining which signs are needed in the independent-sign relaxation. When d=2^m, the code is the m-fold tensor power of the binary [3,2,2] single parity-check code, under a fixed relabeling. In particular it has length N=3^m and dimension d.

To see the three-way split, put h=d/2 and let L,R be the two h-entry halves of q. If s<h, the exponent d−s−1 is h+(h−s−1), so Δ^h=1+shift^h gives the C_h(L+R) chart. If s=h+s′, the submask j is either j′ or h+j′, giving the C_h(L) and C_h(R) charts. At d=1 there is just a single bit. There are no further consistency conditions because any q is possible (recover p from one initial bit and its successive differences).

For a nondyadic d=h+r with h a power of two and 0<r<h, the split is still exact but has a seam. The levels s<r give C_r of the XOR of the first and last r entries of q; s≥h give the separate C_r charts of those two ends. The levels r≤s<h give C_h(Δ^r q) with the levels s<r removed. The repeated difference and overlapping charts matter; independent tensor-block optimization is not automatically valid there.

## Exact size of a comparison bank

For m≥1, every nonempty odd-mark bank has at least **2^m** marks; exactly **3^m** banks attain that minimum. For m≥2 the next weight is **3·2^(m−1)**. The largest weight is exactly **2·3^(m−1)**. These are counts of potentially needed sign reads, not a lower bound on feasible independent variation of actual signs.

Use the recursion (u,v,u+v). Pointwise the weight is twice the size of supp(u)∪supp(v). At the minimum, the pair has one nonzero minimum word, or its two entries are the same minimum word. This gives factor three per level and minimum-support words exactly the products of two-element coordinate supports. If two distinct minimum words are used, their overlap is largest when just one coordinate support differs. That gives the next weight, by induction together with the lower bound coming from a non-minimum input. At m=2 the statement follows directly from the three two-element supports in length three. The upper bound is pointwise from the three outputs always having weight at most two. For equality, label the three coordinate addresses by the nonzero elements of F₄ and evaluate a nonzero F₂-linear functional of their product. This is a multilinear codeword; the product is uniform on the three nonzero elements, two of which pass the functional.

## Exact local circuits and the fair-bit limit

The coefficient columns are the N distinct nonzero pure tensors in (F₂²)^(tensor m), one from each choice of nonzero factor. Their 3-circuits are exactly the coordinate lines, so there are m·3^(m−1). Indeed the sum of two distinct pure tensors is pure if and only if just one factor differs (flatten across a differing factor). Compare the [old Fano circuit ledger](https://github.com/eliottcassidy2000/math/blob/86829f7d4168e7e56ef492bfd87c0093e182f640/05-knowledge/results/matroid_fibonacci_88.out): this bank also has actual 3-circuits, but only the named coordinate triples are such circuits. This is a tensor relation, not an unconstrained tournament orientation.

There are exactly N binom(m,2) four-element relations. To count, group unordered pairs by their sum. A pure sum has m representations (one per coordinate); the other pair sums with multiple representations come from two differing factors, and have three representations (one for each unordered basis in rank two). There are (2/3)N binom(m,2) such rank-two sums. A pair differing in at least three positions has a unique decomposition: flatten at one differing factor and in the row space the only two pure vectors are the two original remainder tensors, since their sum differs in at least two factors. The varying positions are detected by the ranks of one-factor flattenings. Each zero-sum four-set appears once for each of its three pairings, yielding the count.

Let W be the bank size under independent fair top parity bits and write Z=N−2W. Then
```
E Z²=N,   E Z³=2mN,   E Z⁴=3N²−2N+12Nm(m−1).
```
These are the character expansion counts: a product of the sign characters has mean zero unless its coefficient tensors sum to zero. The pair, line, and four-element counts give the moments. In fact Z/√N (and equivalently (W−N/2)/(√N/2)) converges to the standard normal.

For completeness, take any fixed q≥3 and count the zero-sum lists of q *distinct* coefficient tensors. At each coordinate record the q-tuple of its factor labels, so there are at most 3^q coordinate types. For any type that occurs at least twice, apply a linear functional to two copies of that coordinate that selects one factor label: the three squared pure factors a⊗a are linearly independent. Repeat for all repeated types. The relation splits into separate zero-sum sublists whose coefficient tensors agree on every repeated type. Contract the remaining common factors there. Each nonempty sublist must have at least three indices: a singleton is nonzero, and two different terms remain distinct because they could only differ on the singleton-type axes. Hence there are at most floor(q/3) such groups. All but at most 3^q coordinates are constant within each group. Choosing the exceptional positions, factor labels, and the partition bounds the number by
```
O_q((m+1)^(3^q) · N^floor(q/3)).
```
In a fixed kth moment of Z, collect the tensors of odd multiplicity. For q>0 they must be a relation with q≥3, and the remaining even multiplicities cost at most O_k(N^((k−q)/2)) choices. After normalization all such terms vanish. Only ordinary pairings contribute in the limit, giving Gaussian moments and hence the claimed distribution.

This is an independent-bit calculation on the marked no-carry bank, not a distributional claim about consecutive primes. It complements the [corrected Shiu wall result](https://github.com/eliottcassidy2000/math/blob/837d956fd9a3842facd78958606d528c11d9b16c/research/ramanujan_gilbreath_shiu_exact_dyadic_filter_boundary_20261213.md), which only gives nonperiodicity for protected reads. A transfer back to actual heights must couple the comparison signs or use verified binary or capped cuts; a large bank alone does not keep orange cells off the wall.

## Replay

67,582 exact word checks, including the nondyadic split and exhaustive moment identities through depth sixteen.

```js
function pop(x){let n=0;for(;x;x&=x-1)n++;return n;}
function rows(d,q){
 const R=Array.from({length:d},()=>[]);
 for(let t=1;t<=d;t++){const s=d-t;for(let i=0;i<=s;i++)if((i&s)===i)R[s].push((q>>i)&1);q^=q>>1;}
 return R;
}
const weight=R=>R.flat().reduce((s,x)=>s+x,0);
let checks=0;
for(let m=0;m<=4;m++){
 const d=1<<m,N=3**m,W={};let S2=0,S3=0,S4=0;
 for(let q=0;q<1<<d;q++){
  const R=rows(d,q),w=weight(R),z=N-2*w;
  W[w]=(W[w]??0)+1;S2+=z*z;S3+=z**3;S4+=z**4;
  if(m){
   const h=d/2,L=rows(h,q&((1<<h)-1)),R0=rows(h,q>>h),C=rows(h,(q^(q>>h))&((1<<h)-1));
   for(let s=0;s<h;s++)if(R[s].join()!==C[s].join()||R[s+h].join()!==L[s].concat(R0[s]).join())throw [m,q,s];
  }
  checks++;
 }
 const set=Object.keys(W).map(Number).sort((a,b)=>a-b);
 if(set[1]!==d||W[d]!==N||(m&&set.at(-1)!==2*N/3)||(m>=2&&set[2]!==3*d/2))throw [m,set,W[d]];
 if(S2!==N*(1<<d)||S3!==(2*m*N)*(1<<d)||S4!==(3*N*N-2*N+12*N*m*(m-1))*(1<<d))throw [m,S2,S3,S4];
 const cols=Array(N).fill(0);
 for(let i=0;i<d;i++)rows(d,1<<i).flat().forEach((x,j)=>cols[j]|=x<<i);
 if(new Set(cols).size!==N||cols.includes(0))throw [m,"directions"];
 const seen=new Set(cols),sums=new Map();let triples=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const x=cols[i]^cols[j];sums.set(x,(sums.get(x)??0)+1);if(seen.has(x))triples++;
 }
 const quads=[...sums.values()].reduce((s,j)=>s+j*(j-1)/2,0)/3;
 if(triples!==m*N||quads!==N*m*(m-1)/2)throw [m,triples,quads];
}
for(let d=2;d<=10;d++){
 const h=2**Math.floor(Math.log2(d)),r=d-h;
 if(!r)continue;
 for(let q=0;q<1<<d;q++){
  const R=rows(d,q),mask=(1<<r)-1,L=q&mask,B=(q>>h)&mask;
  let u=q;for(let j=0;j<r;j++)u^=u>>1;
  const total=weight(rows(r,L))+weight(rows(r,B))+weight(rows(r,L^B))+weight(rows(h,u).slice(r));
  if(weight(R)!==total)throw [d,q];
  checks++;
 }
}
console.log(checks);
```

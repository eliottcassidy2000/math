# Tree law of the minimal order-bridge graph

The [minimal geodesic register](https://github.com/eliottcassidy2000/math/blob/a6884d2b0b5cd0805273769d138170e8b6f134da/research/elliptic-gold32-minimal-geodesic-bridge-register.md) gives order graphs on 84, 42 and 42 vertices. Their sizes and their distance results do not determine the branching of a random spanning repair tree. The smallest two graphs are in fact isomorphic. Each is a toroidal grid (C_6\square C_6) with a four-rung ladder glued by one terminal rung. The 84-vertex graph is the Cartesian product of this graph with (K_2). This calculation is about the mathematical swap graph in that fixed model.

## The common graph

In the large optimal component, freely permute the two blocks of length three. Each block's adjacent swaps form the six-cycle, so the graph is (C_6\square C_6). In the small component there are two prefix orders differing only by swapping 340 and 543; independently, (603,1865) can be ordered either way. The small graph is therefore a 2-by-2 square. A bridge order inserts a new rung between that square and the large component. On the large side its neighbors form an edge of the six-cycle for the second length-three block, with the first block fixed. From the torus outward the four rungs are:
```
340 1564 782 543 [603 1865]
340 1564 543 782 [603 1865]
340 543 1564 782 [603 1865]
543 340 1564 782 [603 1865]
```
A rail is a swap between consecutive rungs at the same ordering of the bracket. A rung edge swaps just the bracket. The bridge result's neighbor lists ensure there are no further cross edges. At start 55 the independent order of the last pair of labels gives the extra (K_2); the other two starts have at most one tail symbol.

## Compress the torus to one effective edge

Let (T=C_6\square C_6), (	au_T) its spanning-tree count, and (R) the effective resistance of its chosen unweighted edge between the gate vertices. The torus has 36 vertices, 72 edges, and edge transitivity. The weighted [Kirchhoff–Foster identities](https://www.stat.berkeley.edu/users/aldous/RWG/Book_Ralph/Ch9.S2.html) give (R=35/72) and gate-separating two-forest count (b_T=R\tau_T). Any spanning tree after gluing restricts on the torus to either a tree or a two-forest separating the gate. Therefore replace the entire torus by a single gate rung of weight (1/R=72/35) and multiply the final tree polynomial by (b_T). This proof does not require enumerating original named orders.

For an unweighted (m)-rung ladder let (a_0=0,a_1=1) and (a_m=4a_{m-1}-a_{m-2}); these are its tree counts by the tridiagonal determinant. Removing its gate rung makes the first two vertices leaves, leaving (a_{m-1}) trees. For any connected gate graph, the glued count is therefore
```
τ(T glued to m-rung ladder) = τ_T [a_m − (1−R) a_(m−1)].
```
For m=4 this gives (	au_H=(3477/72)\tau_T=28,362,321,407,508,480,000). For the 84-vertex graph the count is (	au_H\det(L_H+2I)/2), namely `130919600209179929608125049517935561801728000000000`. The latter identity follows by adding the two Laplacian eigenvalues 0,2 of (K_2) to those of (H).

## Exact correlated crossing law

In the 42-vertex graph let (I_i) record that the tree uses **both** rail edges across consecutive-rung cut (i), counted from the torus, (i=1,2,3). Each cut must be crossed at least once. For variables (x_1,x_2,x_3), the joint probability-generating function of the three extra crossings is exactly
```
(576 + 428 x1 + 576 x2 + 576 x3
     + 284 x1 x2 + 428 x1 x3 + 432 x2 x3
     + 177 x1 x2 x3) / 3477 .
```
The three marginal double-crossing probabilities are 1317/3477, 1469/3477 and 1613/3477. They are not independent: for instance Cov(I1,I2)=−36864/1343281.

To derive the law, assign the same edge weight (x_i) to the two rails in cut i. The symmetric and antisymmetric subspaces under rail exchange give the weighted path Laplacian (L_P(x)) and (L_P(x)+2\operatorname{diag}(72/35,1,1,1)), respectively. The symmetric Laplacian contributes (m\prod x_i) as the product of its nonzero eigenvalues. Dividing by (2m) for the tree count leaves
```
τ_weighted = (b_T / 2) (Π x_i) det[L_P(x)+2 diag(72/35,1,1,1)].
```
The compulsory crossings account for the factor (prod x_i); the determinant tracks extras. This argument works with an arbitrary ladder length and any positive gate conductance. In particular the extra-crossing law is real stable: the determinant is positive definite at (x=0) and each variable multiplies a positive semidefinite matrix of rank one, ((e_i-e_{i+1})(e_i-e_{i+1})^t). If all variables have strictly positive imaginary parts, a null vector would be annihilated by each of those rank-one matrices (take the imaginary part of its Hermitian quadratic form), and then by the positive definite constant matrix, a contradiction.

The supplied replay uses full weighted Laplacian cofactors on the graph to check every coefficient via eight evaluations. This is an exact measure over all spanning trees, not a claim about how often a particular optimal order or shortest route occurs under an external process.

```js
function result(){
function bare(A){A=A.map(row=>row.map(BigInt));let sign=1n,p=1n;
for(let k=0;k<A.length-1;k++){let i=k;while(i<A.length&&A[i][k]===0n)i++;if(i===A.length)return 0n;if(i!==k){[A[i],A[k]]=[A[k],A[i]];sign=-sign;}const a=A[k][k];
for(let j=k+1;j<A.length;j++)for(let l=k+1;l<A.length;l++){const x=a*A[j][l]-A[j][k]*A[k][l];if(x%p)throw Error("bareiss");A[j][l]=x/p;}
for(let j=k+1;j<A.length;j++)A[j][k]=0n;p=a;}return sign*A.at(-1).at(-1);}
function mat(n,edges){const L=Array.from({length:n},()=>Array(n).fill(0n));for(let [a,b,x=1n] of edges){L[a][a]+=x;L[b][b]+=x;L[a][b]-=x;L[b][a]-=x;}return L;}
const es=[];for(let i=0;i<6;i++)for(let j=0;j<6;j++)es.push([i*6+j,((i+1)%6)*6+j],[i*6+j,i*6+(j+1)%6]);
function ladder(rail){const a=[0,1,36,37,38,39,40,41],e=es.slice();for(let i=1;i<4;i++)e.push([a[2*i],a[2*i+1]],[a[2*i],a[2*i-2],rail[i-1]],[a[2*i+1],a[2*i-1],rail[i-1]]);return e;}
const co=L=>bare(L.slice(1).map(x=>x.slice(1)));
const G=mat(36,es),H=mat(42,ladder([1n,1n,1n])),tg=co(G),th=co(H),dh=bare(H.map((r,i)=>r.map((v,j)=>v+(i===j?2n:0n))));
const b=tg*35n/72n, Q=[];
for(let S=0;S<8;S++){
 const rr=Array.from({length:3},(_,i)=>S>>i&1);
 const A=mat(4,rr.map((x,i)=>[i,i+1,35n*BigInt(x)]));
 for(let i=0;i<4;i++)A[i][i]+=i===0?144n:70n;
 Q.push(bare(A)/(2n*35n**3n));
}
const count=[];
// Multiply by 35 first to evaluate the polynomial with integer coefficients.
let V=[];
for(let S=0;S<8;S++){
 const rr=Array.from({length:3},(_,i)=>S>>i&1);
 const A=mat(4,rr.map((x,i)=>[i,i+1,35n*BigInt(x)]));
 for(let i=0;i<4;i++)A[i][i]+=i===0?144n:70n;
 V.push(bare(A)/(2n*35n**3n));
 let z=V[S];
 for(let T=(S-1)&S;T!==S;T=(T-1)&S){if(S===0)break;z-=count[T];if(T===0)break;}
 count.push(z);
}
if(count.reduce((a,x)=>a+x,0n)*tg/72n!==th)throw Error("PGF");
const P=[];
for(let S=0;S<8;S++){
 const mult=Array.from({length:3},(_,i)=>S>>i&1?3n:2n);let sum=0n;
 for(let T=0;T<8;T++)sum+=count[T]*mult.reduce((a,z,i)=>a*z**BigInt(1+(T>>i&1)),1n);
 if(sum*tg/72n!==co(mat(42,ladder(mult))))throw Error("weighted cofactor");
}
return [tg,th,dh,th*dh/2n,count].map(x=>Array.isArray(x)?x.map(String):String(x));
}
console.log(result());
```

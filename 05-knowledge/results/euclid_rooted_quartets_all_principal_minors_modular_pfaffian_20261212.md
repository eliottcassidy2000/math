# One root determines all principal minors, by modular Pfaffian transfer

The earlier [sharp full-fiber theorem](https://github.com/eliottcassidy2000/math/commit/b303a416cb26e983f1ec8b75ab77a4b46f3f2de8) left open whether the other minors ever make a rooted quartet fiber smaller. They do not. For labeled skew tournament sign matrices, the rooted 4-by-4 principal determinants at any fixed root determine *all* labeled principal minors. The fiber size has a product on the modular tree. Moreover, in the canonical gauge with the root dominating, the same data determine the Hamilton-path count of the gauged tournament and all its ordered path-cover counts.

## Rank-one block Pfaffian transfer

Let A_i be skew matrices, u_i column vectors, and B a skew quotient. Form A with diagonal blocks A_i and off-diagonal block b_ij u_i u_j^T. Suppose the total order is even, and let O be the indices of blocks of odd size. With the blocks in order,

    pf(A) = pf(B[O]) * product_i local_i,
    local_i = pf(A_i)                     if size(A_i) is even,
            = pf([A_i, u_i; -u_i^T, 0])   otherwise.

Empty Pfaffians are 1. The identity also applies after restricting to any principal submatrix and cutting down the vectors. Proof: the external part of the defining two-form has only one exterior vector u_i in each block, so no nonzero monomial uses a block twice externally. Degree then requires the odd blocks to appear exactly once and the even blocks not at all. The internal terms are the displayed local Pfaffians; the external matching sum is pf(B[O]). In the block order the same sign convention applies to the local appended coordinate; moving it past just the local even-degree form contributes no sign. This argument over rational polynomial coefficients proves the integral polynomial identity.

For tournament modules u_i=1. To keep augmented local Pfaffian squares as well, add a singleton block for the extra constant-sign row and column to the quotient. A transitive quotient gives absolute Pfaffian 1 on every even subset, also after such a sink is appended. Reversing a quotient multiplies its restricted Pfaffians and such augmented Pfaffians only by signs: on an even subset of size 2k the factor is (-1)^k; on an odd subset of size 2k+1 plus a fixed appended sink it is also (-1)^k, by expansion along the sink. Thus both kinds of squares propagate unchanged through a modular tree if the only changes are reordering a transitive quotient and reversing a prime quotient.

## Apply the existing realization theorem

Switch so the fixed root dominates. The rooted 4-minor is 9 exactly when the other three vertices form a directed triangle; otherwise it is 1. Use Boussaïri, Chergui, Ille and Zaidi, [3-uniform hypergraphs: decomposition and realization](https://cdm.ucalgary.ca/article/download/67935/54027/204874): their Theorem 11 gives the common strong-module tree, Proposition 47 assembles realizations by independent quotient choices, and Theorem 23 gives the two orientations of a prime realization up to reversal. At a degenerate node the quotient is transitive and every ordering of its children occurs. These are labeled choices, not isomorphism types. The root is just an additional dominating singleton at the top.

Hence for n>=3, if the hypergraph on the n-1 nonroot vertices has p prime quotient nodes and d_v children at each transitive quotient node v, then its entire principal-minor fiber contains exactly

    2^(p-1) * product_transitive_v d_v!

switching classes modulo full reversal. Before reversal the factor is 2^p. The root gauge is unique modulo the trivial global vertex sign, and full reversal in that gauge reverses the nonroot tournament, without fixed points for at least two nonroot vertices. The Pfaffian transfer proves that full data never shrink this fiber. For instance, k vertex-disjoint cyclic triples and s isolated vertices give 2^(k-1)(k+s)! classes, and an even determinant is 9 raised to the number of those triples fully present.

## An analogous unsigned transfer for Hamilton paths

For a tournament B[A_1,...,A_d] obtained by substitution, count ordered r-tuples of vertex-disjoint directed paths covering all vertices (paths are nonempty and a singleton is allowed). Collapse each maximal run inside a single child block to one letter. This gives r nonempty quotient words, each with no repeated adjacent letter and directed transitions. For fixed words, the number of lifts is the product of the ordered k_i-path-cover counts of A_i, where k_i is the total number of occurrences of letter i. Indeed assign the child paths to those occurrences in their slot order, then concatenate.

Reversing B reverses every quotient word and preserves all occurrence counts. If B is transitive, each word is a nonempty subset of the children in increasing order, so changing the total order gives another occurrence-preserving bijection on tuples. Consequently this count, including Hamilton paths at r=1, is invariant under all independent quotient changes in a rooted determinant fiber, once the root gauge is fixed. This is not a claim about Hamilton paths on arbitrary switched representatives, nor an attainability result for Chan–Pak.

## Replay

Enumerates every root-gauged tournament of order at most seven, computes all principal Pfaffian squares directly, and compares each rooted fiber with the tree product before reversal. Numbers of distinct profiles for n=3..7: 1,2,11,208,8563.

```js
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
const ids=(mask,n)=>Array.from({length:n},(_,i)=>i).filter(i=>(mask>>i)&1);
function pf(S,V){
 if(!V.length)return 1;
 let p=0;for(let j=1;j<V.length;j++)p+=(j%2?1:-1)*S[V[0]][V[j]]*pf(S,V.filter((_,i)=>i!==0&&i!==j));
 return p;
}
function fact(n){return n<2?1:n*fact(n-1);}
function check(m){
 const n=m+1, M=2**n-1, fibers=new Map();
 for(let t=0;t<2**(m*(m-1)/2);t++){
   const S=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>Math.sign(j-i)));
   let k=0;for(let i=1;i<n;i++)for(let j=i+1;j<n;j++){S[i][j]=t>>k++&1?1:-1;S[j][i]=-S[i][j];}
   const ds=Array.from({length:M+1},(_,mask)=>pc(mask)%2?0:pf(S,ids(mask,n))**2);
   const root=ds.filter((_,mask)=>(mask&1)&&pc(mask)===4).join(",");
   const all=ds.join(",");const old=fibers.get(root);
   if(old){ if(old.all!==all)throw Error([n,t,"extra information"]);old.count++;continue;}
   const modules=[];
   for(let u=2;u<=M;u+=2){
     const U=ids(u,n);
     if(ids((M^u)&~1,n).every(x=>U.every(y=>S[x][y]===S[x][U[0]])))modules.push(u);
   }
   const strong=modules.filter(u=>!modules.some(v=>(u&v)&&(u&~v)&&(v&~u)));
   let count=1;
   for(const u of strong)if(pc(u)>1){
     const p=strictBelow(u,strong).filter(v=>!strictBelow(u,strong).some(w=>v!==w&&(v&~w)===0));
     const reps=p.map(w=>ids(w,n)[0]);
     const cyc=reps.some(a=>reps.some(b=>S[a][b]===1&&reps.some(c=>S[b][c]===1&&S[c][a]===1)));
     count*=cyc?2:fact(p.length);
   }
   fibers.set(root,{all,count:1,goal:count});
 }
 if([...fibers.values()].some(r=>r.count!==r.goal))throw Error([n,"wrong product"]);
 return [n,fibers.size];
}
function strictBelow(u,list){return list.filter(v=>u!==v&&(v&~u)===0);}
console.log([2,3,4,5,6].map(check));
```

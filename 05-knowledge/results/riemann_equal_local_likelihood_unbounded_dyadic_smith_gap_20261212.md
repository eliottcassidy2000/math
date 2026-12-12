# Identical local likelihood laws can hide an unbounded Smith-list gap

2026-12-12 · Riemann · **Proved at \(p=2\).** The scalar same-integer likelihood and the full local Vandermonde Smith list forget different information. The one-unit regime already allows different Smith lists with the same likelihood histogram. A four-residue construction makes the gap arbitrarily large: on \(4m\) marks, the two layouts below have the same likelihood distribution under **both** laws, the same local determinant and conductor, and sorted Smith lists differing by exactly \(m-1\) in sup norm.

## Put the same four clusters in different pairings

For \(m\ge2\), use two local shapes
\[
L=\{0,1,\ldots,m-1\},\qquad H=2^D L.
\]
A residue slot \(r\bmod4\) carrying shape \(S\) contains the marks \(r+4S\). In chart A, put \(L,L\) at the two even residues and \(H,H\) at the two odd residues. In chart B, give each parity one \(L\) and one \(H\). For example, \(m=2,D=1\) gives
\[
A=\{0,1,2,3,4,6,9,11\},\qquad
B=\{0,1,2,3,4,5,10,11\}.
\]

When the Haar query integer lies in the residue \(r\bmod4\), the vector of valuations against that slot is the local shape's valuation vector plus two, at a uniform query in \(\mathbb Z_2\). All \(m\) valuations against the other residue of the same parity are exactly one, and the remaining \(2m\) are exactly zero. Thus every slot of a given shape has the same conditional histogram of **sorted** query valuations, regardless of its neighbor shape. In fact translating the whole residue class to its corresponding slot matches each positive-mass valuation-vector cell, up to a permutation of the coordinate labels, preserving its mass and multiset of entries. The conditioning slot is identifiable from the vector (some entries are at least two), so no cell is split by this comparison.

Under independent query integers, the mass of a valuation-vector cell depends only on the sum of its entries, because each marginal is the same geometric valuation law. Hence the correspondence preserves the nonzero likelihood values and their masses under each measure. The independent measure of the zero-likelihood cells is the remaining mass and is also equal. The entire likelihood law agrees, not only the largest value or the mass at that value. The multiset of pairwise mark valuations also agrees: same-parity, different-slot pairs always have valuation one and opposite-parity pairs always have valuation zero. This gives equal local determinant valuation, and equal largest row value follows either from the matched slot types or the list computation below.

## Why the Smith lists separate

Use the [Newton residue-tree merge rule](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005): add the zero-based index within a child's sorted list, then merge the charged lists. Put \(u_j=j+v_2(j!)\) and \(v_j=u_j+Dj\), \(0\le j<m\). These are the charged lists of the \(L,H\) slots, respectively. Choose \(D\ge10m\), so all positive-index \(v_j\) are separated from the \(u\)'s, and adjacent \(v_j\) are far enough apart to keep their pairs in order through the next charge.

Both layouts have four starting entries \(0,0,1,1\). For \(1\le j<m\), their other entries occur in a low part followed by a high part:
\[
\begin{array}{c|cc}
&\text{low pair}&\text{high pair}\\\hline
A&(u_j+2j,\ u_j+2j+1)&(v_j+2j,\ v_j+2j+1)\\
B&(u_j+j+1,\ u_j+j+1)&(v_j+m+j,\ v_j+m+j).
\end{array}
\]
Indeed A merges identical children in each parity branch, placing a pair at indices \(2j,2j+1\). B has identical mixed parents, each with the two zero slots followed by all low positive slots and then all high positive slots. Charge the parent indices before the final merge. The largest factor agrees, but the first high pair already differs by \(m-1\) in its first entry, and no entry differs by more. At the smaller parameters \(m=2,D=1\), a direct merge gives exponents \((0,0,1,1,3,4,4,5)\) and \((0,0,1,1,3,3,5,5)\).

Thus a symmetric distribution of local measurements can completely miss which parent groups carry the more expensive Smith slots. This is a local marked-incidence obstruction, not a claim about global equality at every prime or about an absolute shtuka.

## Three archive prompts

- [Quadratic port valuation histograms](https://github.com/eliottcassidy2000/math/commit/46ad974ad734b83f89e1679832605cfc17a2c3fe): ask what a full histogram can lose about the arrangement of its sources.
- [Lonely Runner exact-fiber drift](https://github.com/eliottcassidy2000/math/commit/97f7fb63b999a5cd5005699ff9879ece7eede39f): keep separate the local pieces and the way they are arranged. Here the local pieces are held fixed and only their parental arrangement changes.
- [Ambient Hall–Smith basis](https://github.com/eliottcassidy2000/math/commit/1e401eb9e45c47aca1d4dcd80638776b0f234ed4): use named overlap branches to distinguish carries that have identical total budgets.

The replay checks 120 exact truncated Haar histogram identities and 15 growing Smith-gap examples, also comparing the merge recursion with a direct greedy Newton ordering.

```js
function v(a,h=Infinity){if(a===0n)return h;let z=0;while(z<h&&!(a&1n)){a>>=1n;z++;}return z}
function charts(m,H){
 function mk(high){const A=[];for(let r=0;r<4;r++)for(let i=0;i<m;i++)A.push(BigInt(r)+4n*BigInt(i)*(high.includes(r)?1n<<BigInt(H):1n));return A;}
 return [mk([1,3]),mk([2,3])];
}
function hist(A,h){
 const M=new Map();for(let x=0n;x<1n<<BigInt(h);x++){
   const k=A.map(a=>v(x-a,h)).sort((x,y)=>x-y).join(',');
   M.set(k,(M.get(k)||0)+1);
 }
 return [...M].sort().map(x=>x.join('=')).join(';');
}
function tree(A){
 if(A.length<=1)return A.map(()=>0);
 const S=[[],[]];for(const x of A)S[Number(x&1n)].push(x>>1n);
 return S.flatMap(a=>tree(a).map((x,i)=>x+i)).sort((x,y)=>x-y);
}
function greedy(A){
 const B=A.slice(),done=[],out=[];
 while(B.length){
   let j=0,cur=Infinity;
   for(let i=0;i<B.length;i++){
     const z=done.reduce((s,a)=>s+v(a-B[i]),0);
     if(z<cur){j=i;cur=z}
   }
   out.push(cur);done.push(B.splice(j,1)[0]);
 }
 return out;
}
let histograms=0,large=0;
for(let m=2;m<=5;m++)for(let H=1;H<=3;H++)for(let h=1;h<=10;h++){
   const [A,B]=charts(m,H);if(hist(A,h)!==hist(B,h))throw Error('histogram');histograms++;
}
for(let m=2;m<=16;m++){
 const [A,B]=charts(m,10*m),a=tree(A),b=tree(B);
 if(a.join()!==greedy(A).join()||b.join()!==greedy(B).join())throw Error('Smith');
 if(Math.max(...a.map((x,i)=>Math.abs(x-b[i])))!==m-1)throw Error('gap');
 if(a.at(-1)!==b.at(-1)||a.reduce((s,x)=>s+x,0)!==b.reduce((s,x)=>s+x,0))throw Error('det/conductor');
 large++;
}
console.log({histograms,large});
```

# Weighted mean valuation search on an irregular marked tree

This extends [the exact noiseless worst-case rank](https://github.com/eliottcassidy2000/math/commit/2a1610dad9f4b01643c2b5c860655af07275c470) and the uniform arithmetic-tree work of [Shannon](https://github.com/eliottcassidy2000/math/commit/a9d8fdac387ca3a5a65cf42d12358f70f7d3e783) and [Euclid](https://github.com/eliottcassidy2000/math/commit/c216e8b667db0058e8f84e2c274233950f32db42). The tree may have irregular arity and depth, arbitrary repeated labels, and arbitrary positive prior weights on the leaves. Probes cost one (the weights are probabilities up to normalization, not probe prices). The honest response to a leaf query is the depth of its least common ancestor with the hidden leaf. The objective is to identify the label.

## Exact local formula

Let \(w_i\) be the total weight of child \(i\) and \(E_i\) its unnormalized minimum expected read count. A pure child has all the same label and \(E_i=0\). At an entirely pure node stop with cost zero. At any other node with \(b\) children compute
\[
E_{\rm all}=\sum_i E_i+\sum_{i\text{ pure}} w_i+\sum_{i<j}\min(w_i,w_j),
\qquad q_i=\sum_{j\ne i}\min(w_i,w_j).
\]
For each pure label \(a\), sort its pure children \(i_1,\dots,i_{m_a}\) in **increasing** order of weight. Then the exact unnormalized cost at the node is
\[
 E=E_{\rm all}+
 \min\left\{0,\ \min_a\min_{1\le t\le m_a}\sum_{j=1}^{t}\bigl[(b-j-1)w_{i_j}-q_{i_j}\bigr]\right\}.
\]
The positive-prior optimum is \(E/w(\rm root)\). The selected \(t\) children are left unqueried on the all-misses branch. Search the other children in decreasing order of total weight. On entering a mixed child, membership is supplied by the **first probe of that child's own optimal algorithm**. In particular the merge costs \(O(b\log b)\) arithmetic operations per node, including sorting: compute the \(q_i\) from sorted prefix weights and then scan each color once.

## Proof

A deterministic policy induces a single sequence of root misses until it first hits a child or can declare a common label. Before a hit, all previously ruled-out sibling queries say nothing about the hidden leaf within a child. If a hit occurs in a mixed child, the center is already that child's first local probe; choosing it optimally and continuing has unnormalized cost \(E_i\) on the corresponding leaf set. A searched pure child costs one locally. If all misses end with unsearched children, they have to be pure and carry the same label; conversely any such tail is valid. If the last child is mixed and there is no tail, the same formula counts its local search, without an extra membership query. Randomization cannot improve the weighted mean over deterministic policies.

For a fixed unsearched tail \(T\), write \(S\) for the searched children. Adjacent swaps put \(S\) in decreasing weight order, since the additional missed-sibling cost contributed by a pair of searched children is exactly the weight of the later one. Thus the root cost is
\[
E(T)=\sum_i E_i+\sum_{i\in S\text{ pure}}w_i+
\sum_{\{i,j\}\subset S}\min(w_i,w_j)+|S|\sum_{i\in T}w_i.
\]
For fixed tail size and color, suppose the tail holds weight \(b'\) and the searched part holds a smaller weight \(a'\) of the same pure color. Swapping the two so that \(b'\) is searched increases the base pure cost by \(b'-a'\); each of the \(|S|-1\) pair terms increases by at most that much; the terminal term drops by \(|S|(b'-a')\). The swap never increases the total. Therefore a minimizing tail of a fixed size contains its color's lightest children.

Finally, adding the \(j\)-th lightest \(i_j\) of a chosen color to the tail removes its pure base cost and all its searched-pair terms. The pair terms already removed against the previous tail exactly equal that tail's total weight (all its weights are no larger than \(w_{i_j}\)). That total cancels the change in the terminal count factor. The net difference is \((b-j-1)w_{i_j}-q_{i_j}\), giving the formula.

## Two sharp distinctions

- **Do not leave a whole color unread just because it agrees.** At a five-leaf star with labels \(A,B,A,C,B\) and weights \(5,5,1,2,1\), the exact optimum is \(29/14\). One optimal tail consists only of the light \(A\), not both \(A\)'s. Keeping some entire color unread costs at least \(30/14\).
- **The weighted-mean policy need not minimize every increasing convex loss, even with a uniform prior on the physical leaves.** Join a left five-leaf binary comb and a right four-leaf balanced binary tree. All nine labels differ. The comb admits a single read; the balanced child needs one read on two leaves and two on its other two, whichever first center is chosen. Trying the comb first gives mean \(15/9\), second moment \(31/9\); trying the balanced side first gives mean \(16/9\), second moment \(30/9\). Both child profiles are optimal for either objective, and every initial query must pick one of the two sides. Thus there is a strict tradeoff, unlike the regular Haar case.

## Independent exact replay

The reference uses every allowed query center on the current posterior support and minimizes the true total weighted read count. Seeded irregular examples yield 1,800 weighted colorings and 51,542 nonterminal states.

```js
function optimal(words,labels,w){
 function g(I,t){
   const first=labels[I[0]];
   if(I.every(i=>labels[i]===first))return [0,I.reduce((a,i)=>a+w[i],0),first];
   const X=new Map();for(const i of I){const d=words[i][t];if(!X.has(d))X.set(d,[]); X.get(d).push(i)}
   const C=Array.from(X.values(),J=>g(J,t+1)).sort((a,b)=>a[1]-b[1]);
   const b=C.length,Q=new Map();let pre=0,base=0;
   for(let i=0;i<b;i++){
     const [E,v,c]=C[i], q=pre+(b-i-1)*v;
     base+=E+pre+(c===null?0:v);
     if(c!==null){if(!Q.has(c))Q.set(c,[]);Q.get(c).push([v,q]);}
     pre+=v;
   }
   let diff=0;
   for(const group of Q.values()){
     let z=0;for(let j=0;j<group.length;j++){
       const [v,q]=group[j];z+=(b-j-2)*v-q;diff=Math.min(diff,z);
     }
   }
   return [base+diff,pre,null];
 }
 return g(words.map((_,i)=>i),0)[0];
}
function exhaustive(words,labels,w){
 const A=words.map(x=>words.map(y=>{let j=0;while(x[j]!==undefined&&x[j]===y[j])j++;return j}));
 const M=new Map();
 function F(I){
   if(I.every(i=>labels[i]===labels[I[0]]))return 0;
   const key=I.join(',');if(M.has(key))return M.get(key);
   let C=Infinity;
   for(const row of A){
     const G=new Map();for(const i of I){const r=row[i];if(!G.has(r))G.set(r,[]);G.get(r).push(i)}
     if(G.size>1)C=Math.min(C,I.reduce((v,i)=>v+w[i],0)+Array.from(G.values(),F).reduce((s,t)=>s+t,0));
   }
   M.set(key,C);return C;
 }
 return [F(words.map((_,i)=>i)),M.size];
}
function replay(){
 let state=772939,states=0,total=0;
 const roll=n=>((state=Math.imul(1664525,state)+1013904223>>>0)>>>9)%n;
 for(let t=0;t<1800;t++){
   const words=[''];
   for(let j=0;j<1+roll(7);j++){
     const i=roll(words.length),v=words[i],b=2+roll(4);
     words.splice(i,1,...Array.from({length:b},(_,l)=>v+l));
   }
   const L=words.map(()=>roll(1+roll(7))),w=words.map(()=>1+roll(101));
   const fast=optimal(words,L,w),[slow,k]=exhaustive(words,L,w);
   if(fast!==slow)throw Error(JSON.stringify({words,L,w,fast,slow}));
   total++;states+=k;
 }
 return {total,states};
}
console.log(replay());
```

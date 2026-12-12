# Paley banks minimize the worst slope loss of a balanced cyclic palette

For the [cyclic-copy CRT palette](https://github.com/eliottcassidy2000/math/commit/743fea6c5e68e88f97ae7e6cb6ad35114d4a999f), let the two banks in prime alphabet $i$ be a subset $B_i\subset\mathbb F_{p_i}$ of size $r_i$ and its complement. The bits $\epsilon_i$ encode the bank. At slope tuple $\lambda$ project each row $x$ to
\[
 x_i-\lambda_i\epsilon_{i+1}(x_{i+1})\quad(i\bmod k),\qquad k\ge2 .
\]
If $L(\lambda)$ counts missing projected addresses, then the **entire** loss profile is the product
\[
 L(\lambda)=2^{k-1}\prod_i C_i(\lambda_i),\qquad
 C_i(h)=r_i-\lvert B_i\cap(B_i+h)\rvert .
\]
Consequently the balanced banks of sizes $(p_i-1)/2,(p_i+1)/2$ have exact optimal worst-slope loss
\[
 \min_{(B_i)} \max_\lambda L(\lambda)
 =2^{k-1}\prod_i\left\lceil\frac{p_i+1}{4}\right\rceil
\]
for odd primes. It is attained by the nonzero quadratic residues in each alphabet. This optimizes the distribution of losses within the cyclic-copy architecture, not the total number of rows required to cover, and not a solution of the underlying integer basis problem.

## Exact factorization by bank crossings

If two rows collide and differ in coordinate $i$, the successor bit must differ. Their height differences therefore propagate around the whole cycle. All coordinates differ and the two bit words are complementary. Any one bit-word class itself projects injectively, because all its offsets are fixed, so a collision bucket can contain at most two rows.

Fix an unordered pair of complementary bit words. In coordinate $i$, its collision constraint is that a given bank element lands in the opposite bank under translation by $+\lambda_i$ or $-\lambda_i$. The crossing count is $C_i(\lambda_i)$ in either direction: the sizes of intersections with a translate are even functions of the translate. There are no remaining cross-coordinate constraints once the bit words have been fixed. Hence this word pair contributes exactly $\prod_i C_i(\lambda_i)$ collision pairs. Every such pair deletes one address, and there are $2^{k-1}$ unordered complementary pairs. In particular the total loss summed over all slopes, $2^{k-1}\prod_i r_i(p_i-r_i)$, is bank-independent at fixed sizes, since each bank/opposite-bank pair contributes to exactly one crossing translation. Minimax bank design can flatten the loss, not remove it.

## The minimax half banks

For any size-$r$ bank in $\mathbb F_p$,
\[
 \max_h C(h)\ \ge\left\lceil\frac{r(p-r)}{p-1}\right\rceil
\]
by averaging over nonzero shifts. Half banks have lower bound $\lceil(p+1)/4\rceil$. For the bank $B$ of nonzero squares, the elementary [Paley quadratic-character calculation](https://doi.org/10.1002/sapm1933121311) gives, for $h\ne0$,
\[
 |B\cap(B+h)|=(p-3-\chi(h)-\chi(-h))/4 .
\]
Indeed expand the two square indicators $(1+\chi(x)-1_{x=0})/2$, using $\sum_x\chi(x(x-h))=-1$; the latter follows by completing the square and counting pairs with prescribed nonzero difference of squares. Thus $C(h)=(p+1+\chi(h)+\chi(-h))/4$. For $p\equiv3\bmod4$ it is constant on all nonzero shifts, and for $p\equiv1\bmod4$ its maximum is the required ceiling. Since the maximizing slopes can be chosen independently in each alphabet, the product achieves the joint lower bound.

## What this full read still forgets

For prime $p$ and nontrivial $B$, $C(h)>0$ at every nonzero $h$: otherwise $B$ is invariant by a generator of the additive group. So ratios of loss readings, changing one slope at a time, recover all relative crossing counts in that coordinate. The known bank size and total crossing sum fix their scale. Thus the loss profile recovers exactly the local autocorrelations, not generally the banks themselves. For example in $\mathbb F_{17}$ the banks
\[
 \{0,1,2,4,5,11\},\qquad \{0,1,2,4,7,8\}
\]
have equal autocorrelations at all shifts, yet are not affinely equivalent. For shifts $1,\ldots,8$ their common intersection sizes are $(3,2,2,2,1,2,2,1)$; the other nonzero shifts follow by evenness. The replay tests all 272 affine maps. Swapping these two banks in just one alphabet of an otherwise fixed cyclic palette preserves every slope loss exactly.

## Exact replay

The script compares 148,225 direct projected rows with the product formula, tests the Paley extremum, and verifies the homometric pair.

~~~js
const ps=[5,7,11], ranges=ps.map(p=>Array.from({length:p},(_,j)=>j));
const banks=ps.map(p=>new Set(Array.from({length:(p-1)/2},(_,j)=>(j+1)**2%p)));
let words=[[]];for(const A of ranges)words=words.flatMap(w=>A.map(x=>[...w,x]));
const mod=(x,p)=>(x%p+p)%p;
function cross(A,p,s){return [...A].filter(x=>!A.has(mod(x+s,p))).length;}
for(const slopes of words){
 const hist=new Map();
 for(const w of words){
  const key=w.map((x,i)=>mod(x-slopes[i]*Number(banks[(i+1)%3].has(w[(i+1)%3])),ps[i])).join(",");
  hist.set(key,(hist.get(key)||0)+1);
 }
 const pred=4*ps.reduce((z,p,i)=>z*cross(banks[i],p,slopes[i]),1);
 if(words.length-hist.size!==pred||[...hist.values()].some(n=>n>2))throw Error("loss");
}
for(let i=0;i<ps.length;i++){
 const p=ps[i];if(Math.max(...ranges[i].map(s=>cross(banks[i],p,s)))!==Math.ceil((p+1)/4))throw Error("Paley maximum");
}
const A=new Set([0,1,2,4,5,11]),B=new Set([0,1,2,4,7,8]);
for(let s=0;s<17;s++)if(cross(A,17,s)!==cross(B,17,s))throw Error("homometry");
let affine=0;
for(let u=1;u<17;u++)for(let v=0;v<17;v++)affine+=+[...A].every(x=>B.has(mod(u*x+v,17)));
if(affine)throw Error("unexpected equivalence");
return {slopes:words.length,projectionChecks:words.length**2,affineTests:272};
~~~

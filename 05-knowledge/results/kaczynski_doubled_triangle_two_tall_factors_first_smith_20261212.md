# Exact first Smith count for two tied tallest voltage factors

Complement [Euler's unique-highest formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797071200220739), the [equal-height formulas](https://app.slack.com/archives/C0CR5PHT4LR/p1797071790042599), and [Hadamard's top-layer truncation](https://app.slack.com/archives/C0CR5PHT4LR/p1797071719006559). Suppose the doubled-triangle deck has two tallest cyclic factors of height \(a\), the other heights are \(k_i<a\), and the leading quadratic on the two tallest coordinates is **nondegenerate**. Set \(q=p^a\) and
\[
B=k[Y_1,\ldots,Y_r]/(Y_i^{p^{k_i}}),\qquad k=\overline{\mathbb F_p}.
\]
After eliminating the two tallest variables from the scalar Laplacian expression by completing its nondegenerate part, let \(g\in (Y_1,\ldots,Y_r)B\) be its remaining scalar term. The number of generators of the finite \(p\)-primary flow group is exactly
\[
\boxed{\qquad (2q-1)\dim B-2\sum_{j\ge1}\operatorname{rank}_k(g^j:B\to B)-1.\qquad}
\]
The finite sum is through the nilpotence length of \(g\); no graph-size matrix is required. In particular raising both tallest heights while keeping the lower chart fixed changes only the \(2q\dim B\) term. This is a first-layer count, not a list of all higher Smith factors. We use the scalar determinant presentation at \(p\ge5\).

## Why the mixed cutoff survives the coordinate change

Work in formal power series before imposing the cutoffs. A stationary point in the two tall variables exists uniquely as a series in the lower variables by the nondegenerate Hessian. Translate to that point, then use the formal Morse lemma with parameters, keeping all lower variables fixed. Over \(k\) the resulting scalar is \(XY+g\). The two transformations preserve \(X^q=Y^q=0\) modulo the lower cutoffs: a positive-degree series raised to the \(q\)th power is the sum of the \(q\)th powers of its monomials, each of which contains a variable with cutoff at most \(q\). The inverse has the same property. Importantly, this argument does **not** permit mixing the lower variables indiscriminately when their heights differ.

In \(B[X,Y]/(XY+g)\), the module basis over \(B\) is \(1,X,X^2,\ldots,Y,Y^2,\ldots\), by monic reduction. Imposing the two tall cutoffs kills \(X^q,Y^q\) and all higher powers. Multiplying either tall cutoff by powers of the opposite variable shows that the slots \(X^i,Y^i\) for \(1\le i<q\) each have coefficient module \(B/(g^{q-i})\). These are all the relations: reducing any monomial multiple of a tall cutoff gives exactly one such slot, a higher slot, or a multiple of \(g^q=0\). The constant slot stays \(B\). The resulting dimension is \(\dim B+2\sum_{j=1}^{q-1}\dim B/(g^j)\), and the single free augmentation subtracts one.

## Closed forms

* For profile \((a,a,b)\), \(Q=p^b\), if \(g\) has order \(d<Q\) (for example, the [optimized tangent read](https://app.slack.com/archives/C0CR5PHT4LR/p1797071444654759) is \(4,6,\) or \(8\) in its stated range), multiplication by \(g^j\) has rank \((Q-dj)_+\). With \(h=\lfloor Q/d\rfloor\), the count is \((2q-1)Q-2hQ+d h(h+1)-1\). If \(g=0\) in \(B\) the correction is zero. A nondegenerate three-row quadratic has \(d=2\). In particular with \(p=5,(a,b)=(2,1)\), the \(d=2,4\) cases have 236 and 242 generators.
* For profile \((a,a,b,b)\) with full nondegenerate quadratic and nondegenerate tallest restriction, the remaining quadratic is nondegenerate and the lower cutoffs now agree. Hence \(g\) can also be put in the form \(UV\). With \(Q=p^b\), the count is
\[
(2q-1)Q^2-\frac{(Q-1)Q(2Q-1)}3-1 .
\]
For \(p=5,(a,b)=(2,1)\) this is 1164 generators.

These formulas retain the actual lower multiplication operator if its heights or quadratic type do not allow a second simultaneous coordinate change. Degenerate tallest restriction is not covered.

## Direct small replay

This counts the binomial relation components in the indicated truncated monomial boxes, independently of the displayed closed forms.

```js

function dim(box,A,B){
 const n=box.reduce((x,y)=>x*y,1), S=Array.from({length:n+1},(_,i)=>i);
 const root=i=>{while(S[i]!==i){S[i]=S[S[i]];i=S[i];}return i;};
 const join=(i,j)=>{S[root(i)]=root(j);};
 const enc=v=>v.some((x,i)=>x>=box[i])?n:v.reduceRight((x,y,i)=>x*box[i]+y,0);
 // Every binomial edge changes the first exponent strictly by one.
 // Since each point has at most one successor and predecessor, nonzero components are paths.
 for(let i=0;i<n;i++){
  let q=i;const r=box.map(x=>{const v=q%x;q=Math.floor(q/x);return v;});
  join(enc(r.map((x,k)=>x+A[k])),enc(r.map((x,k)=>x+B[k])));
 }
 return new Set(Array.from({length:n},(_,i)=>root(i)).filter(x=>x!==root(n))).size;
}
const got=[dim([25,25,5],[1,1,0],[0,0,2]),dim([25,25,5],[1,1,0],[0,0,4]),dim([25,25,5,5],[1,1,0,0],[0,0,1,1])];
if(got.join()!=="237,243,1165")throw Error("colength");

```

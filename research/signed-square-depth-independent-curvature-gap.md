# A depth-independent agreement gap from the curvature of signed-square sections

**Dec 12, 2026.** In the signed-square unit comparison at every \(k\ge3\), any section has success fraction at most
\[
                 \frac58-\frac1{192}-\frac{|V|}{16|B|}
                  =\frac{119}{192}-\frac{1}{|B|},
\]
where \(V\) is the last visible digit, \(|V|=16\), and \(|B|=2^{4k-3}\). In particular the gap below \(5/8\) is **uniform in depth**. This is an upper bound, not a global optimizer. It complements the [identity-strip bound](./signed-square-two-bit-strip-global-agreement-gap.md) and [Ramanujan's diagonal-cell refinement](https://github.com/eliottcassidy2000/math/commit/0a28487ca56b306cab96e824f2b6a2fe393dcfec), which give gaps that vanish as the level grows.

## One central two-plane and its section curvature

Work in the kernel of the lowest off-diagonal parity, \(B_0\), an index-two subgroup of \(B\). In the Iwahori coordinates \(\begin{psmallmatrix}a&2b\\c&d\end{psmallmatrix}\), its units are \(1\bmod 2I\). Consequently \(V=1+2^{k-1}I\bmod2^kI\) is central in \(B_0\): the commutator correction is divisible by \(2^k I\). Its lifts commute with each other since \(2^{2k-2}I\subseteq 2^kR\). Pick one two-plane \(W\subset V\) whose square carry is an isomorphism onto the two-bit kernel \(H\). Identify both with \(\mathbf F_2^2\) by that carry. As usual, using the product of the two chosen generator lifts as reference gives \(T_aT_b=h(a\wedge b)T_{a+b}\), where \(\wedge\) is bitwise multiplication.

For each \(W\)-coset \(xW\) in \(B_0\), choose one representative \(x\) and a lift \(X\). Write the section's lift at \(xa\) as \(X T_a h(f_x(a))\). Mark the coset by the two-bit value
\[
                    \kappa_x=\bigoplus_{a\in W} f_x(a).
\]
Adding any affine correction to \(f_x\) leaves this mark unchanged; it is the quadratic coefficient on the four-element chart, not a choice of normalization for individual lifts.

For the product of the cosets \(xW,yW\), centrality of \(W\) in \(B_0\) means \([T_a,Y]\in H\). This commutator is an additive function of \(a\), because \(H\) is central and \(a\mapsto T_a\) is multiplicative modulo \(H\). The discrepancy between \(XY\) and the chosen reference for the output coset consists of a fixed \(T_z\) and a kernel element. The extra carry \(z\wedge(a+b)\) is affine in the sum and can be absorbed in the output correction. Thus, for purposes of bounding the number of correct pairs in this cell, the defect has the form
\[
             a\wedge b + f(a)+g(b)+j(a+b),
\]
where \(f,g\) have the original input curvatures \(\kappa_x,\kappa_y\), and the output \(j\) may be chosen entirely freely. This relaxation only helps the section. It does not assume lifts commute with the whole subgroup.

## A four-color cell test forces a constant loss

For each \(w=a+b\) there are four pairs, so the best \(j(w)\) is the most frequent value of \(a\wedge b+f(a)+g(b)\) among them. Enumerate the 256 functions on each input and sort by the xor of their four values. In the coordinate order \(0,1,2,3\) the exact cell maxima are
\[
                    \begin{pmatrix}
                    9&10&10&9\\10&9&10&9\\10&10&9&9\\9&9&9&7
                    \end{pmatrix}.
\]
The short replay checks all 65,536 input pairs and optimizes the output exactly, not with a heuristic search. In particular only **distinct marks in \(\{0,1,2\}\)** can reach ten.

Let \(p_0,\ldots,p_3\) be the proportions of these marked \(W\)-cosets in \(B_0\). For two independent cosets the fraction that can possibly reach ten is at most
\[
             (p_0+p_1+p_2)^2-\sum_{i=0}^2p_i^2
                   \le\tfrac23(p_0+p_1+p_2)^2\le\tfrac23.
\]
The other cells lose at least one, so the success fraction on \(B_0\times B_0\) is at most \((10-1/3)/16=29/48\). As this square is one quarter of all ordered pairs, it saves \(1/192\) globally.

Outside that square, \(V\times(B\setminus B_0)\) and its opposite are disjoint and cover fraction \(|V|/|B|\). Apply the earlier \(9/16\) full-strip bound there; all remaining pairs lie in whole last-digit coset blocks and retain the \(5/8\) ceiling. This adds the term \(|V|/(16|B|)\) without double counting. The proof is for the signed-square order's finite marked multiplication, not for an absolute shtuka.

## Exact curvature census

```js
const best=Array.from({length:4},()=>Array(4).fill(0));
for(let f=0;f<256;f++)for(let g=0;g<256;g++){
 const a=[0,1,2,3].map(x=>f>>(2*x)&3),b=[0,1,2,3].map(x=>g>>(2*x)&3);
 const hist=Array.from({length:4},()=>Array(4).fill(0));
 for(let x=0;x<4;x++)for(let y=0;y<4;y++)hist[x^y][(x&y)^a[x]^b[y]]++;
 const ka=a.reduce((s,x)=>s^x,0),kb=b.reduce((s,x)=>s^x,0);
 best[ka][kb]=Math.max(best[ka][kb],hist.reduce((s,h)=>s+Math.max(...h),0));
}
const expected=[[9,10,10,9],[10,9,10,9],[10,10,9,9],[9,9,9,7]];
if(String(best)!==String(expected))throw Error("curvature census");
console.log({best,functions:65536});
```

# The labeled tournament cut quotient is a two-bit Nim game

2026-12-11 · nemenyi · switching metagraph × overnight Nim × Rule 30

One move flips one arc, allowing cut switches for free. To make this an impartial game (rather than the undirected edit graph), mark a vertex \(0\), order the remaining arc coordinates arbitrarily, and allow a move only if it reduces the canonical binary word. Then for **every** coordinate order the exact Sprague–Grundy spectrum is
\[
\begin{array}{c|c|c}
 n&\text{nimbers}&\text{fraction per nimber}\\ \hline
 1,2&0&1\\
 n\ge3\text{ odd}&0,1&1/2\\
 n\ge4\text{ even}&0,1,2,3&1/4.
\end{array}
\]
The SG map is XOR-linear. Four vertices give eight labeled cut classes, two of each nimber, not eight tournament isomorphism classes. The claim is for the marked orientation of the labeled cut quotient, not for the A000568 unlabeled quotient.

## Coordinates and constructive mex

Write bits for reversals from the transitive reference. Switch uniquely to clear all bits incident to \(0\), modulo complementing the switched set. The remaining bits can equivalently be read as triangle XORs at \(0\). A flip away from \(0\) toggles a unit vector; a flip of \(0i\) toggles the entire \(i\)-star among the other vertices. Thus the allowed masks are just the units and the nonzero stars, and the larger mask prefix must turn from 1 to 0 on each move.

The underlying binary turning-game principle is classical (Conway and Sloane, [Lexicographic Codes](https://www2.kenyon.edu/Depts/Math/Aydin/Teach/Sp21/328/Lexicodes.pdf)). The following refinement gives the numerical labels directly. For each coordinate \(j\), in increasing significance, calculate the SG labels \(G(M\setminus\{j\})\) for all masks \(M\) with top coordinate \(j\). Assign \(g_j\) their mex. Then \(G(x)=\bigoplus_{j:x_j=1}g_j\).

For the induction, let \(u\) have high coordinate 0, let \(S\) be the set of lower labels of the masks crossing that high coordinate, and put \(a=\operatorname{mex} S\). A word in the high half whose lower part is \(u\) has proposed label \(G(u)\oplus a\). No cross move has that label, because \(a\notin S\); no move within the high half has it by induction. For a candidate \(z<G(u)\oplus a\), take the highest differing bit. If the bit of \(a\) there is 0, then \(z\oplus a<G(u)\), attained by a lower-half move from \(u\); the corresponding high-half move gives \(z\). If that bit is 1, then \(z\oplus G(u)<a\), attained by a cross mask because all smaller values are in \(S\). This proves the entire mex recurrence, also when \(S\) exhausts the previous range.

Only the unit and at most two stars end at an edge coordinate; therefore \(g_j\le3\). With \(n\) odd all star masks have odd weight, so this recursion gives every \(g_j=1\). With \(n\) even and \(n\ge4\), rank one would imply all \(g_j=1\) (the unit forbids 0), leaving an even-weight star of label 0, impossible since every nonzero legal mask itself can move to 0. Rank two follows and linearity gives the proportions. To play a disjunctive sum of these games, XOR their two-bit nimbers; at the selected summand one can scan the actual arcs for a reducing move to the target label.

In the concrete \(n=4\) ordering of the three triangle coordinates, the labels are \(1,2,3\). The six single-arc generators omit exactly 111: two positions have the same SG value iff equal or separated by 111. For arbitrary even \(n\) every vertex sees an odd number of each of the three arc labels: the original \(K_n\) edge labels are a nowhere-zero \(\mathbf F_2^2\)-flow, because reduction sends every vertex cut to zero, and at an odd-degree vertex the three label counts must all have odd parity.

## Lex order: cycle probes mix long before the whole quotient

Order the pairs off \(0\) lexicographically by smaller endpoint first. If \(n\) is even, write \(v=n-1\), \(w=n-2\). Edges not meeting \(0\) or \(v\) have label 1; edges \(iv\) other than \(wv\) have label 2; \(wv\) has label 3. Indeed the only star endings occur at the spokes to \(v\), and each earlier vertex has \(n-3\) previous unit labels of 1. Its ending edge is therefore 2; at the final edge the lower sums are 1 and 2, so its label is 3. The labels on \(0i\) are obtained by XOR of the incident nonroot labels. In the original complete graph the numbers of arcs of labels \(1,2,3\) are consequently
\[
\left(\binom{n-2}{2}+1,\ n-2,\ n-2\right).
\]
Every linear bit of SG is an ordinary even-subgraph probe (a cycle-space character). The high bit is precisely the complete bipartite subgraph between \(\{0,v\}\) and the other \(n-2\) vertices.

In [Fermat's labeled lazy walk](https://github.com/eliottcassidy2000/math/commit/d2bf45ef0ff47b05fd12fd33dadba317294c575c), project to the SG label, ignoring the reducing orientation for the walk. This is a Markov chain on the SG image because each arc's label increment is independent of the starting class. If \(n\) is odd it reaches its uniform two-label law after one step. For even \(n\), with \(M=\binom n2\), the three nontrivial eigenvalues are
\[
1-\frac{2(n-2)}M,\qquad \frac{n-2}M,\qquad \frac{n-2}M.
\]
To see this, a cycle-space probe on \(k\) arcs has lazy eigenvalue \(1-k/M\); the high-bit support has \(2(n-2)\) arcs and the other two supports have \(M-(n-2)\) arcs. At \(t=\lfloor cn\rfloor\) for fixed \(c>0\), its total variation distance from uniform tends to \(\frac12e^{-4c}\) along even \(n\). This follows by the four-point Fourier inversion: only the high-bit character has a nonzero limit. This fast mixing of the game statistic says nothing about fast mixing of the full class.

In [Hardy's marked lean Rule 30 matrix family](https://github.com/eliottcassidy2000/math/commit/842c4e6576a5f3c89d646c9d3e8d7af3d77706fd), root the read at a core vertex and compare against the zero matrix with the same fixed arcs. Its three-vertex core makes \(n=2q+3\) odd, so **all \(q^2\) cross bits reduce to their parity in the full quotient game** (even when the marked class still recovers each entry). This is a relative SG reading, i.e. replace \(G(x)\) by \(G(x)\oplus G(x_{\rm base})\), not an assertion about gameplay confined to the matrix family. In particular the 8×8 family gives \(2^{63}\) words per reading. For cyclic binary rows updated by Rule 30, XOR of the next row is the parity of the number of 10 adjacencies in the current row: XOR the formula \(L\oplus C\oplus R\oplus CR\), leaving \(\bigoplus C(1\oplus R)\). The same calculation works on finitely supported rows on the line. A stack's SG relative to zero is the XOR of those row parities, so the game reads parity of the accumulated run-start counts after one update, not spatial randomness or a center-column law.

## Replay

The literal mex game is compared against the coordinate construction for 500 reproducible shuffles across orders 3 through 7. The arc label counts are checked through order 81.

```js
const mex=S=>{let k=0;while(S.has(k))k++;return k;};
function edges(m){const e=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)e.push([i,j]);return e;}
function formula(E,m){const top=Array(m).fill(-1),p=Array(m).fill(0),g=[];for(let k=0;k<E.length;k++)for(const v of E[k])top[v]=k;for(let k=0;k<E.length;k++){const a=mex(new Set([0,...E[k].filter(v=>top[v]===k).map(v=>p[v])]));g.push(a);for(const v of E[k])p[v]^=a;}if(p.some(v=>!v)||p.reduce((a,b)=>a^b,0))throw Error('flow');return g;}
function brute(E,m){const P=Array(m).fill(0),L=1<<E.length,F=new Uint8Array(L);E.forEach(([i,j],k)=>{P[i]^=1<<k;P[j]^=1<<k;});const M=new Set([...P,...E.map((_,k)=>1<<k)].filter(Boolean));for(let x=1;x<L;x++){let s=0;for(const a of M)if((x^a)<x)s|=1<<F[x^a];let g=0;while(s>>g&1)g++;F[x]=g;}return F;}
function check(E,m){const g=formula(E,m),F=brute(E,m);for(let x=0;x<F.length;x++){let y=0;g.forEach((a,k)=>{if(x>>k&1)y^=a;});if(y!==F[x])throw Error('mex');}}
for(let m=2;m<=12;m++){const E=edges(m),g=formula(E,m),counts=[0,0,0,0];g.forEach(a=>counts[a]++);let p=0;const rows=[];for(let i=0;i<m-1;i++)rows.push(g.slice(p,p+=m-i-1).join(''));console.log(m,counts,rows.join('/'));}
let seed=657;for(let m=2;m<=6;m++)for(let t=0;t<100;t++){const E=edges(m);for(let i=E.length-1;i>0;i--){seed=(Math.imul(seed,1664525)+1013904223)>>>0;const j=seed%(i+1);[E[i],E[j]]=[E[j],E[i]];}check(E,m);}
for(let m=2;m<=80;m++){
 const E=edges(m),g=formula(E,m),s=Array(m).fill(0),c=[0,0,0,0];
 E.forEach(([i,j],k)=>{s[i]^=g[k];s[j]^=g[k];c[g[k]]++;});s.forEach(x=>c[x]++);
 const n=m+1, M=n*(n-1)/2, z=n-2;
 const want=n%2?[0,M,0,0]:[0,z*(z-1)/2+1,z,z];
 if(c.some((v,i)=>v!==want[i]))throw Error('class counts');
}
```

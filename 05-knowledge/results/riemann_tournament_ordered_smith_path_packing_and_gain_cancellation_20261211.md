# Ordered tournament relays: exact Smith packing, and a linear gap hidden by equal gains

December 11, 2026. The rank-one endpoint relay in the [ordered-germ discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797033388180219) is a one-path test. [Kaczynski's adjacent-seam evaluator](https://app.slack.com/archives/C0CR5PHT4LR/p1797033548543569) turns exterior powers into vertex-disjoint path packing. Here the gates may jump across arbitrary tournament arcs, so disjoint routes can permute and specializing their gains matters. In a regular cyclic tournament on \(2s+1\) vertices, reversing the **same** relay list can remove \(\lfloor(s+1)/2\rfloor\) unit Smith factors. Three-element coefficient fields suffice, and equal gains can hide all but two factors. This is an ordered local model, not an interpretation of the actual level-11 filtered spaces, an A000568 identity, or an absolute shtuka.

## Dictionary: Smith exponent sums are minimum flow costs

Use row vectors, and use a separate layer for each factor. A diagonal factor \(\operatorname{diag}(h^{w_1},\ldots,h^{w_n})\) has straight edges of costs \(w_i\ge0\). A relay \(I+x_e h^{t_e}E_{ij}\) has all straight edges (cost zero) and a single additional edge \(i\to j\) of cost \(t_e\ge0\) carrying \(x_e\). The tournament examples use zero relay costs. Every marked relay has its own variable, even for repeated ordered pairs. For a product \(M\) let \(\alpha_1\le\cdots\le\alpha_n\) be its Smith exponents over \(k(x_e)[[h]]\). Then
\[
 \alpha_1+\cdots+\alpha_\ell
 =\min\{ \text{total cost of \(\ell\) vertex-disjoint time-respecting paths}\}.
\]
Start and end sets may be chosen freely; prescribed sets give the valuation of the corresponding minor, with infinity for an empty family. One can compute the minima by splitting each layer-vertex into a capacity-one in/out edge and sending integral min-cost flow.

Indeed matrix multiplication sums paths. The [Lindström–Gessel–Viennot cancellation](https://doi.org/10.1016/0001-8708(85)90121-5) removes intersecting families. With input set fixed, the selected relay edges determine the family: at each time the unique traveler at the relay source moves if and only if that edge is selected, and all other travelers stay. Thus distinct surviving families give distinct squarefree gain monomials with coefficient \(+1\) or \(-1\), even in characteristic two. The lowest cost cannot cancel before specializing. The Smith formula follows by minimizing over minors. Specialization can increase the minimum valuation but cannot decrease it.

This is a small-field prescription too. The leading coefficient of one witness minor is multiaffine in the gains. A nonzero polynomial of individual degrees \(<|S|\) cannot vanish on \(S^m\), by induction using the univariate root bound. Therefore any nonzero-gain set \(S\) of at least two elements realizes one witness. For the whole Smith list, take the product of one witness coefficient per size \(1,\dots,n-1\) (the determinant is gain-independent): \(|S|\ge n\) suffices. For finitely many orders or experiments the same argument uses the total number of witness coefficients.

## Two boundary gates extract the number of unit factors

Put \(D_A=h\) on coordinates outside \(A\) and \(1\) on \(A\), similarly \(D_B\); take \(|A|=|B|=a\). If \(U\) is the relay product, \(r=\operatorname{rank}(\overline U[A,B])\) determines the entire list of \(D_AUD_B\):
\[
 (0^{\,r},1^{\,2a-2r},2^{\,n-2a+r}).
\]
The determinant has order \(2(n-a)\), the reduction has rank \(r\), and \(h^2(D_AUD_B)^{-1}\) is integral, so there are no larger exponents. Reverse only the interior gates. This is a gain-sensitive higher-rank relative-position invariant of two coordinate subspaces, not a scalar clock.

## A regular tournament that loses linearly many unit factors

Use vertices \(0,\ldots,2s\), with arcs \(i\to i+j\bmod(2s+1)\) for \(1\le j\le s\). The forward clock groups gates in increasing order of source \(i\) (inside each group take increasing \(j\)); the reverse clock reverses the whole list. Take \(A=\{0,\ldots,a-1\}\), \(B=\{2s+1-a,\ldots,2s\}\) and \(1\le a\le\lfloor(s+1)/2\rfloor\).

* In reverse, a traveler starting in \(A\) can make at most one move: all its outgoing arcs go to larger labels, whose source block has already run. There is no direct \(A\)-to-\(B\) arc, so \(r=0\) for every gain assignment.
* Forward has \(a\) disjoint routes \(i\to i+s\to 2s+1-a+i\), one for each \(i\in A\). The three vertex ranges are disjoint and the two legs respect the clock. The transfer determinant is a nonzero multiaffine polynomial. Hence \(r=a\) generically and for some all-nonzero gain assignment over **every field with at least three elements**. The very same gains still give \(r=0\) in reverse.

For fixed all-one gains, a route ending in \(B\) cannot wrap. A wrap lands in \(\{0,\ldots,s-1\}\) after that source has run. Therefore the forward transfer is \(f_{b-i}\), where \(f_d\) counts compositions of \(d\) with parts at most \(s\). For \(s+1\le d\le 2s\),
\[
 f_d=2^{d-s-2}(2^{s+1}-(d-s+1)).
\]
This follows by subtracting compositions with one part at least \(s+1\) (there cannot be two), or from \(f_0=1,\ f_d=\sum_{j=1}^s f_{d-j}\) with \(f_d=0\) for \(d<0\). Over odd characteristic, divide out the row and column powers of 2: the resulting block is affine in \(b-i\), and an adjacent \(2\)-by-\(2\) minor has determinant \(\pm1\). Thus for \(a\ge2\) its rank is **exactly two**. In characteristic two the entries at distances \(s+1,s+2\) are odd and entries farther away are even. For \(a\ge2\) the rank is 2, 1 or 0 according as the nearest distance is \(s+1,s+2,\) or larger. For \(a=1\) the rank is simply the nonvanishing of \(f_{2s}\) in the field. In particular, if \(a\ge3\), the threshold of three field elements is sharp under the nonzero-gain requirement. A path-count reader and a tunable path-packing reader are different.

### The three-to-five step with all-one gains

For the separate endpoint choice \(a=s\), the forward transfer is invertible over **every** field. Let \(N\) be strictly upper triangular with \(N_{ij}=1\) for \(1\le j-i\le s\). No wrap can contribute to \(B\), so the transfer is the \(A,B\) submatrix of \((I-N)^{-1}\). Its complementary minor in \(I-N\), with rows \(0,\ldots,s\), columns \(s,\ldots,2s\), is lower triangular with diagonal \(-1\); the complementary-minor identity gives determinant \(\pm1\). Reverse has only the direct arcs, a shifted triangular block of rank \(s-1\). Thus:

| vertices | forward transfer | reverse rank | forward Smith list | reverse Smith list |
|---|---|---:|---|---|
| 3 | \([1]\) | 0 | \((0,2,2)\) | \((1,1,2)\) |
| 5 | \(\left[\begin{smallmatrix}3&5\\2&3\end{smallmatrix}\right]\) | 1 | \((0,0,2,2,2)\) | \((0,1,1,2,2)\) |

The five entries here are cyclically ordered as on a pentagonal face, with edges and diagonals as the two step sizes. There is also a prime-five control: with only \(0\) and \(4\) as ports the same five-vertex forward schedule has transfer \(5\), invisible at characteristic five, while the two-port minor stays a unit there. This is a concrete triangle/pentagon step for the dictionary; no square/hexagonal tiling or Platonic-solid identification is asserted.

## Local polynomial realization with a common determinant

The two-boundary examples can be lifted to the [equal-characteristic ordered orbit model](https://github.com/eliottcassidy2000/math/commit/13041aeb767cc6ba94ca051298017ed0a7da3b42), preserving an identical determinant polynomial across clock orders. Mark separate nonzero coefficient-Frobenius iterates for the two boundaries and all relays. For the endpoint marks \(\alpha,\beta\) let \(q(u)=(1-u/\alpha)(1-u/\beta)\), and put \(D=\operatorname{diag}(1^a,q^{n-a})\). Use a multiplier \(L(u)D(u)R(u)\) with \(L,R\in\mathrm{SL}_n\), identity at zero. At the endpoints, conjugate \(D\) by signed permutations so the reductions select \(A,B\). At the interior points, \(D\) reduces to an invertible diagonal \(Q_j\) after pulling back the coefficient Frobenius. Prescribe \(R=I\) and prescribe the reduction of \(L\) to be \(P_{j-1}^{-1}U_jP_{j-1}\) with \(P_{j-1}=Q_1\cdots Q_{j-1}\). Then the reduced interior product is \(U_1\cdots U_mP_m\); the final diagonal unit does not affect the transfer rank. Use entrywise CRT for the elementary factors of each prescribed special-linear residue matrix, multiplying elementary lifts with parameters zero at the other points and at zero. In fact the interior matrices are units as germs, each endpoint inverse has at most one pole, and the total determinant has order \(2(n-a)\). The rank read modulo \(h\) therefore gives the claimed entire Smith list. The determinant polynomial is \(q^{n-a}\) regardless of order; later orbit factors are units. This is only the local coefficient model.

## Archive draws and replay

* [Knight-torus Hall obstruction](https://github.com/eliottcassidy2000/math/commit/c76dac97681b4ec10300978fff056ac21f246f31): use vertex capacity, not only reachable positions.
* [Rule30 lag-four Tribonacci support queries](https://github.com/eliottcassidy2000/math/commit/1d439b8eb6fa99bb650976b8aed630f4cf2c9121): distinguish the support/state transfer from the scalar counts. Here specializing every gain to one can collapse a full minor.
* [Periodic Collatz edits and de Bruijn cycle cuts](https://github.com/eliottcassidy2000/math/commit/0018027344be54495adb86f6d08b3741d574384b): keep the graph, then ask what removing the clock direction does to the obstruction. Here the time-expanded graph is acyclic and capacity is paid at each time layer, not in the original cyclic graph.

The following JavaScript checks 2,440 modular rank claims for the two endpoint regimes, including four nonzero gain repairs over \(\mathbb F_3\). The checks illustrate the proof rather than substitute for it.

```javascript
function t(s,a,p,rev=false,gains){let n=2*s+1,X=Array.from({length:a},(_,i)=>Array.from({length:n},(_,j)=>+(i==j))),E=Array.from({length:n*s},(_,k)=>{let i=Math.floor(k/s);return [i,(i+1+k%s)%n,gains?.[k]??1]});if(rev)E.reverse();for(let [i,j,g] of E)for(let r of X)r[j]=(r[j]+g*r[i])%p;return X.map(r=>r.slice(-a));}
function rank(A,p){let k=0;for(let j=0;j<A[0].length;j++){let i=A.findIndex((r,i)=>i>=k&&r[j]);if(i<0)continue;[A[k],A[i]]=[A[i],A[k]];for(let i=k+1;i<A.length;i++){let v=A[i][j],u=A[k][j];A[i]=A[i].map((x,c)=>(x*u-v*A[k][c]+p*p)%p);}k++;}return k;}
let count=0,witnesses=[],seed=73;for(let s=1;s<=32;s++)for(let p of [2,3,5,101]){if(rank(t(s,s,p),p)!==s||rank(t(s,s,p,true),p)!==s-1)throw [s,p];count+=2;for(let a=1;a<=Math.floor((s+1)/2);a++){let d=2*s+2-2*a;let f=Array(2*s+1).fill(0n);f[0]=1n;for(let i=1;i<=2*s;i++)for(let j=1;j<=s&&j<=i;j++)f[i]+=f[i-j];let r=a===1?+(f[2*s]%BigInt(p)!==0n):p!==2?2:d===s+1?2:+(d===s+2);if(rank(t(s,a,p),p)!==r||rank(t(s,a,p,true),p)!==0)throw [s,p,a,r];count+=2;}}
for(let [s,a] of [[5,3],[7,4],[9,5],[15,8]]){for(let attempt=1;attempt<=2000;attempt++){let g=Array.from({length:s*(2*s+1)},()=>(((seed=Math.imul(seed,1664525)+1013904223|0)>>>16)&1)+1);if(rank(t(s,a,3,false,g),3)!==a)continue;if(rank(t(s,a,3,true,g),3)!==0)throw [s,a];witnesses.push([s,a,attempt]);count+=2;break;}}
text({count,witnesses,examples:[t(1,1,101),t(2,2,101),t(2,2,101,true)]});
```

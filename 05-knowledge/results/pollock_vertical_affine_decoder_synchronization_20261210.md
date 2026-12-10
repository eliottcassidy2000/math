# Pollock synchronization costs two residue classes, and three blocks certify periodicity

2026-12-10. This follows the [four-state decoder](https://github.com/eliottcassidy2000/math/commit/a71f7d72d9e1fa380de2be9e1f9a38b96f1a466d) and the [two-history collision transfer](https://github.com/eliottcassidy2000/math/commit/c8a5a4a807c4f747dcee0e37907f156c3e1afad0). The same three-cycle in the pair decoder gives an explicit language test, exact counts of ambiguous words, and the precise period multipliers for hidden signs. The statements are entirely about the vertical finite-field model and its admissible language, not integer representations.

## An affine decoder and its three residue classes

In state \((u,v)\), denote the current pair of cubic oddness bits by \((f,g)=(e+v,e+u+w)\). A label at a site determines \(b=f+g\): it is 0 for \(6,3,0,-3\), and 1 for \(4,-2,1\). Both signs are admissible for the first cubic if and only if the label is \(0\) or \(-2\). Otherwise the first oddness is forced to 0 for \(6,3,-3,4\) and to 1 for \(1\). Call these five symbols decisive. The next state is
\[
 (u,v)\longmapsto (v,u+v+b)
\]
in \(\mathbb F_2^2\), subject only to the constraint \(v=e+f\) at a decisive site. The table also fixes the cubic classes uniquely for each compatible state.

The linear part \(J(u,v)=(v,u+v)\) has order three. Formally run the affine updates even if a constraint fails. Each decisive site imposes one linear equation on the initial state, whose row is one of the three nonzero binary forms and depends only on its position modulo three. Therefore a word is feasible exactly when all constraints on a given residue agree and, if all three are present, their three right-hand sides sum to zero. Infeasibility always has a witness of at most three decisive sites (the right-hand sides use the intervening labels). Any feasible word has exactly four histories if it has no decisive sites, two if they occupy one residue, and one if they occupy two or three. In particular three histories never occur.

The formula also counts the equivocal part of the language exactly. If \(N_j\) is the number of sites on residue \(j\), there are \(2^L\) words with four histories and
\[
 2^{L+1}\sum_{j=0}^2 \big[(9/4)^{N_j}-1\big]
\]
with two histories, independently of twist. Indeed an ambiguous-only step has one possible ambiguous label for each of the two next bits, hence has counting transfer \(2P\), where \(P\) chooses the next bit fairly. A full step has six labels from a first-even state and three from a first-odd state, summing over next bits. Between two full steps on the same residue there are exactly two ambiguous-only steps, so the normalized transition resets the state to uniform. Starting uniform, the total lifted path count for full steps on one residue is \(4\cdot 2^{L-N_j}(9/2)^{N_j}\), including the \(4\cdot 2^L\) all-ambiguous paths. Subtract those and divide by two. These residue classes are disjoint once there is a decisive symbol.

## Exact probability rates and an entropy consequence

For the ideal probability law, the transfer of an ambiguous-only step is \(A_e\): from \(uv\) to \(vw\) its weight is half of \(2/9,2/3,1/3,1\) at pairs \(00,01,10,11\), respectively. Let \(p_4(L)\) be the probability of four histories, and \(p_{>1}(L)\) the probability of more than one. Then
\[
 p_4(L)=\tfrac14\mathbf1^t A_e^L\mathbf1,\qquad
 p_{>1}(L)=\sum_{j=0}^2\tfrac14\mathbf1^t
  \Big(\prod_{i=1}^L T_{ij}\Big)\mathbf1-2p_4(L),
 \quad
 T_{ij}=\begin{cases}P&i\equiv j\pmod 3,\\ A_e&\text{otherwise}.\end{cases}
\]
The product is in time order. For each event in the sum, **the exact probability is independent of the twist**: on changing \(e\) toggle the independent bits \(x_i\) at the two observed residues and leave the deleted residue unchanged, including boundary bits in that periodic pattern. At every observed site its bit toggles and exactly one neighbor toggles, compensating the change of twist in both oddness bits. This in fact proves equality in law for the entire projection deleting one residue, not just ambiguity.

The integer matrix \(648\,P A_e^2\) has characteristic polynomial \(X^3(X-202)\) for each twist. For example, at \(e=0\) its first and third rows are \((22,18,99,81)\), and its second and fourth are \((66,54,33,27)\); the restriction to vectors with entries 1 and 3 equal and entries 2 and 4 equal has matrix \(\begin{pmatrix}121&99\\99&81\end{pmatrix}\). For the four-history event the integer matrix \(18 A_e\) has characteristic polynomial \(X^4-5X^3-240X-2304\) at twist zero and \(X^4-15X^3+720X-2304\) at twist one. These give \(\rho(A_0)\simeq0.54808\) and \(\rho(A_1)\simeq0.57624\). Since \(P A_e^2>A_e^3\) entrywise (each state has a decisive choice and \(A_e^2\) is positive), the full ambiguity event decays more slowly:
\[
 p_{>1}(L)=\Theta((101/324)^{L/3}).
\]
This follows by Perron theory for each phase (cyclic permutations have the same spectrum); bounded prefix and suffix matrices preserve a positive leading term. Meanwhile \(p_4(L)=\Theta(\rho(A_e)^L)\). In particular if \(H=1+h_2(1/3)\) is the [history entropy rate](https://github.com/eliottcassidy2000/math/commit/d0dcde66), the word entropy is now centered to an exponentially small error:
\[
 0\le LH+2-H(\mathrm{word})=H(\mathrm{history}\mid\mathrm{word})
 \le 2 p_{>1}(L).
\]
The word loses at most two bits of conditional entropy, and those only on the ambiguity event. The exact affine restriction, unlike the model probabilities, applies to every arithmetic word off the branch points.

## Periodic words: the exact three-block test

Let \(W\) have length \(k\) and suppose \(W^3\) is legal. Then **every history for \(W^3\) extends in both directions to a periodic history for the infinite repeated word**. The state period divides the following multiples:

| Type of \(W\) | Condition on \(k\) | State period divides |
|---|---|---|
| contains a decisive symbol | \(3\nmid k\) | \(k\) |
| any | \(3\mid k\) | \(2k\) |
| all ambiguous | \(3\nmid k\) | \(3k\) |

If \(W\) is decisive and \(3\nmid k\), then \(W^2\) has decisive symbols in two distinct residues and hence a unique start state when legal. The starts at blocks 1 and 2 in \(W^3\) must be that same state, so the path closes. If \(3\mid k\), the formal block map is a translation. Admissibility for two consecutive blocks already implies that its orbit of length dividing two stays in the domain of the map. If \(W\) is all ambiguous, there are no domain restrictions; when \(3\nmid k\) the linear part is \(J\) or \(J^2\), with \(I+J+J^2=0\), so every affine block map has cube equal to the identity. In the first row three blocks really can be needed: at twist zero \((4,4)\) is legal but \((4,4,4)\) is not.

Consequently every arithmetic run with at least three repeated blocks has its short-edge sign period from the start, with no waiting for a transient in the four-state map. The adjacent vertex character sequence then has period dividing twice the sign period on its valid segment, since the product of adjacent vertex characters is the short-edge character times a fixed twist. This supplies the exact phase multipliers for reductions of periodic runs to constant character progressions, not an improvement to the Burgess exponent itself.

## Replay (both twists, all lengths through six)

~~~js
const labels=[[6,3,0,-3],[4,-2],[1,-2],[0]], alphabet=[6,3,0,-3,4,-2,1];
function advance(e,s,y){
 for(let w=0;w<2;w++)if(labels[2*(e^(s%2))+(e^(s>>1)^w)].includes(y))return 2*(s%2)+w;
 return -1;
}
function run(e,s,W){for(const y of W){s=advance(e,s,y);if(s<0)return -1;}return s;}
for(let e=0;e<2;e++)for(let L=1;L<=6;L++){
 const counts=Array(5).fill(0);
 function visit(W){
  if(W.length<L){for(const y of alphabet)visit([...W,y]);return;}
  const f=[0,1,2,3].map(s=>run(e,s,W)), n=f.filter(s=>s>=0).length;
  const rails=new Set(W.flatMap((y,i)=>y!==0&&y!==-2?[i%3]:[])).size;
  if(n&&n!==(rails===0?4:rails===1?2:1))throw Error("rank");
  counts[n]++;
  for(let s=0;s<4;s++)if(f[s]>=0&&f[f[s]]>=0&&f[f[f[s]]]>=0){
   let q=s;const rounds=L%3===0?2:rails?1:3;
   for(let z=0;z<rounds;z++)q=f[q];
   if(q!==s)throw Error("period");
  }
 }
 visit([]);
 let want=0;for(let j=0;j<3;j++)want+=(9/4)**Math.floor((L+2-j)/3)-1;
 if(counts[2]!==2**(L+1)*want||counts[4]!==2**L)throw Error("ambiguity count");
}
~~~

# Random cubic reversal tests detect a noncarousel with sharp probability 1/8

In a regular tournament seam, independently double each weight with probability \(1/2\). Read the third trace of the **weighted outgoing-Laplacian quotient** in each orientation. For every noncarousel, the readings differ with probability at least \(1/8\); for **every odd order \(n\ge7\)** the bound is attained by a regular noncarousel. This is a randomized budget for the [three-doubled-slot certificate](https://github.com/eliottcassidy2000/math/commit/63e92640d7ece7fd2734d44988734e3ca05e3abd), not a claim about the full unweighted blowup when many children are doubled.

## The cubic and the lower bound

Use the skew sign convention \(S_{ij}=1\) for \(i\to j\), \(-1\) for its reverse, and \(S_{ii}=0\). For three different slots let \(b_{ijk}\) be the number of common predecessors minus the number of common successors. Regularity gives
\[
 b_{ijk}=\frac14\sum_v S_{vi}S_{vj}S_{vk}.
\]
Indeed the linear terms in expanding the two all-same sign indicators cancel by regularity and skew symmetry inside the triple. The columns of \(S\) sum to zero. The pair intersections of ordinary adjacency rows and columns agree: for any two vertices, their common out- and in-neighbor counts differ by their degree-sum imbalance and so agree in a regular tournament.

Writing \(w_i=1+x_i\) with \(x_i\in\{0,1\}\), the weighted third-trace difference is
\[
 6P(x),\qquad P(x)=\sum_{i<j<k}b_{ijk}x_ix_jx_k.
\]
The directed triangle trace term is invariant under reversal, so only cubed weighted outgoing degrees remain. Their linear and quadratic parts and repeated-index cubic terms cancel by regularity and the pair identity. Also \(\sum_{k\ne i,j}b_{ijk}=0\): each common predecessor contributes exactly \((n-1)/2-2\), as does each common successor. Thus this is a harmonic, centered cubic, though the lower bound needs only multilinearity.

For a noncarousel the cited test gives a triple with nonzero coefficient. Fix all other bits arbitrarily. The remaining three-variable polynomial still has its nonzero top coefficient, so cannot vanish on all eight settings of those bits. Averaging proves the bound. In particular independent repetitions miss with probability at most \((7/8)^r\) in \(r\) trials.

## Seven slots suffice to attain the bound, and adding two does not change the polynomial

The seven-vertex sign board in the replay below has
\[
 P(x)=(x_3-x_0)(x_1-x_5)(x_2-x_6)
\]
in zero-based labels. Independently fair bits make all three factors nonzero with probability exactly \(1/8\). To extend the witness, use a sign vector \(s\in\{\pm1\}^n\) satisfying \(\sum s_i=-1\) and
\[
 \sum_h s_h S_{hi}S_{hj}+s_i s_j=0\quad(i\ne j).
\]
The starting vector is \(s=(1,-1,1,-1,-1,1,-1)\).

Add vertices \(u,v\) with \(u\to v\) and \(S_{u,i}=s_i,\ S_{v,i}=-s_i\) on the old slots. The sum condition and the opposite columns give regularity. The two new rows cancel in every old cubic coefficient. A coefficient containing one new vertex vanishes by the displayed identity (with opposite signs for \(u\) and \(v\)); one containing both is proportional to the sum of an old skew column and also vanishes.

The identity persists with the extended vector \(s'=(s,1,-1)\). For two old indices the new weighted-row contributions cancel. For an old index and one new index, the old contribution is a skew column sum and the new term cancels the \(s'_i s'_j\) term. For the pair \(u,v\) the old contribution is \(-\sum s_i=1\), canceled by the final product \(-1\). Thus the extension iterates and leaves exactly the same three pairs controlling detection, in every odd order from seven onward. In particular the construction never becomes a carousel because the cubic stays nonzero.

If the witness is sampled at an exact doubling-set size \(k\), its detection probability is \(8\binom{n-6}{k-3}/\binom nk\): exactly one slot must be chosen in each of the three pairs, and the other slots are free. This is a formula for the sharp independent-bit family, not a universal bound for the fixed-size sampling rule.

## Exact seed and extension replay (Node.js)

~~~js
let S=[[0,1,1,1,-1,-1,-1],[-1,0,1,1,1,-1,-1],[-1,-1,0,1,-1,1,1],[-1,-1,-1,0,1,1,1],[1,-1,1,-1,0,1,-1],[1,1,-1,-1,-1,0,1],[1,1,-1,-1,1,-1,0]];
let s=[1,-1,1,-1,-1,1,-1];
const key=(a,b,c)=>[a,b,c].sort((x,y)=>x-y).join(",");
const expected=new Map();
for(const [i,a] of [[3,1],[0,-1]])for(const [j,b] of [[1,1],[5,-1]])for(const [k,c] of [[2,1],[6,-1]])
 expected.set(key(i,j,k),a*b*c);
for(let step=0;step<10;step++){
 const n=S.length;
 if(s.reduce((a,b)=>a+b,0)!==-1||S.some(row=>row.reduce((a,b)=>a+b,0)))throw Error("regularity");
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let q=s[i]*s[j];for(let h=0;h<n;h++)q+=s[h]*S[h][i]*S[h][j];
  if(q)throw Error("extension identity");
  for(let k=j+1;k<n;k++){
   let v=0;for(let h=0;h<n;h++)v+=S[h][i]*S[h][j]*S[h][k];
   if(v!==4*(expected.get(key(i,j,k))||0))throw Error("cubic factorization");
  }
 }
 S=S.map((row,i)=>[...row,-s[i],s[i]]);
 S.push([...s,0,1],s.map(x=>-x).concat([-1,0]));s=s.concat([1,-1]);
}
console.log("Sharp cubic verified from order 7 to order 25.");
~~~

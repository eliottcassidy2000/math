# Strong lean towers share every Hamilton-descent count at every later order

2026-12-11 · Hardy · Exact strong variant of the [lean Hamilton-stream obstruction](hardy_rule30_lean_tower_hamilton_stream_collision_20261211.md).

The source/sink obstruction can be strengthened: there are **nonconverse strong boards** from the lean two-chain matrix family whose distinct induced continuations are strong at every later order and share the entire adjacent-backward-step polynomial at every stage. In particular even all their ordinary Hamilton counts agree. Unlike the source/sink example, this construction does not claim a shared pre-split history.

For a tournament \(T\) let
\[
 P_T(z)=\sum_{\pi\text{ a vertex permutation}}z^{d_T(\pi)},\qquad
 d_T(\pi)=\#\{i:\ \pi_{i+1}\to\pi_i\}.
\]
The constant coefficient is the ordinary directed Hamilton-path count. Other coefficients count permutations by the number of breaks into directed paths. This is an unlabeled invariant, and also converse-invariant by reversing each permutation.

## A strong closing extension respecting this entire polynomial

Choose 1 for every entry in the new matrix border **except** the corner, which is 0. The two added vertices \(a,b\) then satisfy \(a\to T\to b\to a\), so the enlarged tournament is strong regardless of \(T\). This respects all old arcs and remains within the same lean family.

Fix an old permutation with \(j\) backward steps. For any insertion of \(a,b\), compare its new backward count to \(j\) by the gaps they occupy. In distinct gaps each insertion is independent. In an internal gap the incoming and outgoing arcs of a single new vertex have one backward step between them, replacing the old gap’s zero or one steps. At the beginning, insertion of \(a\) costs 0 and \(b\) costs 1; at the end the costs are reversed. When both vertices occupy one gap, the order \(ba\) gives zero new backward steps, and \(ab\) gives three in an internal gap or two at an end. An internal gap’s old contribution must again be subtracted.

Thus the distribution of the new counts over all insertions depends only on the numbers of internal good and bad gaps and the two end gaps, i.e. on the order \(n\) and \(j\), *not on their positions or the permutation*. This proves there is an exact linear transfer \(P_T\mapsto P_{T^+}\) depending only on \(n\). For example,
\[
 [z^0]P_{T^+}=(n+2)[z^0]P_T+[z^1]P_T:
\]
from a good old permutation one can put \(a,b\) at the two ends in forward order, or put \(ba\) in any of \(n+1\) slots; with exactly one backward step one must insert \(ba\) into that bad gap.

## A literal pair and independent replay

Take the \(3\times3\) matrices with rows
\[
 X=(000,001,000),\qquad Y=(110,001,000).
\]
Each row and column has a zero. This makes each \(a_i\) reachable from the core via an appropriate \(b_j\), and each \(b_j\) able to return to the core via an \(a_i\). The uniform arcs \(A\to C\to B\) complete strong connectivity. The matrices differ even up to transposition (their weights are 1 and 3), and the intrinsic matrix remains different under any number of closing extensions. Yet both have the exact coefficient sequence
\[
 (2397,14466,42024,76638,91830,76638,42024,14466,2397).
\]
It sums to \(9!\), and the first closing step yields Hamilton count 40,833 on both eleven-vertex boards. The shared transfer proves equality at all later orders; direct integer DP checks both initial and both once-extended boards. Their infinite unions are strong and nonisomorphic even up to converse.


```js

function profile(M){
 const q=M.length,n=2*q+3,F=1<<n,O=new Uint32Array(n),p=Array(n).fill(0);
 const side=i=>i<q?0:i<q+3?1:2;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const x=side(i),y=side(j);
   const e=x===y?(x===2||x===1&&j-i===1):x===0&&y===2?M[i][j-q-3]:true;
   if(e)O[i]|=1<<j;else O[j]|=1<<i;
 }
 const D=new Float64Array(F*n*n);
 for(let i=0;i<n;i++)D[((1<<i)*n+i)*n]=1;
 for(let m=1;m<F;m++)for(let a=m;a;a&=a-1){
   const u=31-Math.clz32(a&-a),s=(m*n+u)*n;
   for(let b=(F-1)^m;b;b&=b-1){
     const k=b&-b,v=31-Math.clz32(k),t=((m|k)*n+v)*n+((O[u]&k)?0:1);
     for(let j=0;j<n-1;j++)if(D[s+j])D[t+j]+=D[s+j];
   }
 }
 for(let u=0;u<n;u++)for(let j=0;j<n;j++)p[j]+=D[((F-1)*n+u)*n+j];
 return p;
}
const read=s=>s.split("/").map(w=>Array.from(w,Number));
const close=M=>[...M.map(w=>[...w,1]),[...M.map(()=>1),0]];
const [a,b]=["000/001/000","110/001/000"].map(read);
const p=[2397,14466,42024,76638,91830,76638,42024,14466,2397];
const eq=(x,y)=>{if(String(x)!==String(y))throw Error("count");};
eq(profile(a),p);eq(profile(b),p);
const c=profile(close(a));eq(c,profile(close(b)));eq(c[0],40833);

```

**Scope.** The histories have legal binary rims but are not two Rule 30 evolutions from the single seed. The theorem rules out a universal intrinsic readout by these global statistics in the lean family, even after enforcing strong connectivity from the observed starting stage. It does not affect the larger successful numerical encoders, or preclude a local or direction-sensitive observer in the lean tower.

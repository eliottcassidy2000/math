# Bad characteristic: even every two-factor spectrum can miss a three-factor gate

**PROVED.** At even order over \(\mathbb F_2\), there are two ordered families of invertible binary boards whose spectra agree for **every registered word of length at most two**, including repetitions and independently chosen registrations, but whose length-three traces differ. This is stronger than failure of a two-trace-only repair. The example is on the zero-total stratum. It marks a boundary of the [real mixed-trace repair](https://github.com/eliottcassidy2000/math/commit/190729d345f931a23f2cf4d8d1afd09816848a3a) and the [modular unit-total classification](https://github.com/eliottcassidy2000/math/commit/25436e7d06c7a7c303b09f44d2d5f38af7b5f7a4).

## Exact criterion for shifting a doubly invariant anchor

Work over a field of characteristic dividing n, with \(e=\mathbf1,\ w=e^T,\ J=ew\). Then \(we=0\) and \(J\) acts by zero both on the constant line \(L=ke\) and on the quotient by L. It also acts by zero on \(H=\ker w\) and on the quotient by H. Every permutation registration preserves both L and H.

Suppose a named anchor A preserves both L and H. Compare a family containing A with the family in which this one named member is replaced by \(A+tJ\), \(t\ne0\); keep the other named members \(B_i\) unchanged, and assume \(wB_i e=0\) for every i. Then:

* Every length-one and length-two registered **trace** agrees. For the first-order terms this follows from \(\operatorname{tr}(JB_iQ)=wB_i e=0\) and \(QJ=JQ=J\). A potential quadratic term is zero since \(J^2=0\).
* If each \(B_i\) preserves at least one of L or H, then every length-one and length-two registered **characteristic polynomial** agrees. In any word containing the changed member and at most one distinct partner, use the flag preserved by the partner. The unchanged and changed operators induce identical maps both on the flag and on its quotient, so the diagonals of their products coincide. The flag may be different for different pairs.
* There is exact equality of spectra at **every** word length if either all \(B_i\) preserve L or all \(B_i\) preserve H. The same argument now uses a single common flag for all words.
* If some \(B_i\) does not preserve L and some \(B_j\) does not preserve H (possibly the same member), then a word of length three detects the change. Specifically
\[
 \operatorname{tr}\!\left((A+tJ)B_jQ B_i\right)
 -\operatorname{tr}(AB_jQ B_i)=t\,wB_jQ B_i e.
\]
Here \(wB_j\) and \(B_i e\) are both nonconstant. For nonconstant row r and column c, choose coordinates with \(r_a\ne r_b,\ c_i\ne c_j\). The difference of two permutation matrices that exchange just the matching at these positions is \((e_a-e_b)(e_i-e_j)^T\), up to sign. Thus \(rQc\) cannot vanish for all Q, over any field. This proof does not split the nonsplit constant line.

Consequently the third word is a necessary and sufficient diagnostic for this anchor-shift family once the first two words' traces agree: a common invariant flag gives no test at all; opposite one-sided invariances give a genuine third-order gate even if **all** pair spectra were saved. This scope does not classify arbitrary nonunit-total spectral fibers.

## Four-by-four binary witness, and extension to every even order

Use indices 1 through 4 and set, over \(\mathbb F_2\),
\[
 A=I,\quad A'=I+J,\quad
 B=I+(e_1+e_2)e_3^T,\quad
 C=I+e_4(e_1+e_3)^T.
\]
Each is invertible: A is the identity, and every other added rank-one increment squares to zero. All are binary charts of zero total. The board B preserves H but not L, and C preserves L but not H. With the identity registration throughout, the trace difference on ACB is \(wCB e=(e_1+e_3)^T(e_1+e_2)=1\). Meanwhile the pair-spectral condition above applies to every pair of family labels, also when both equal the anchor. The same formulas with I of size n give a witness for every even n≥4. The use of characteristic two is essential to the asserted equalities for these binary entries; it does not identify their integer spectra.

The [matrix-halves register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) suggests keeping the middle flag as an explicit mark. Pairwise compatible flags need not be a common flag. This is a finite composition obstruction, not a claim about absolute descent.

~~~js
const n=4, I=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
const J=I.map(r=>r.map(()=>1)),add=(A,B)=>A.map((r,i)=>r.map((v,j)=>v^B[i][j]));
const M=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,v,i)=>s^(v&B[i][j]),0)));
const B=I.map(r=>r.slice()),C=I.map(r=>r.slice());B[0][2]=B[1][2]=1;C[3][0]=C[3][2]=1;
const U=[I,B,C],V=[add(I,J),B,C],trace=A=>A.reduce((s,r,i)=>s^r[i],0);
function perm(L){
 if(!L.length)return [[]];
 return L.flatMap((x,i)=>perm(L.filter((_,j)=>j!==i)).map(s=>[x,...s]));
}
const P=perm([0,1,2,3]).map(s=>I.map((_,i)=>I[s[i]]));
function pol(A){
 let t=0;
 for(const s of perm([0,1,2,3])){
  let v=1;for(let i=0;i<n;i++)v=((i===s[i]?v:0)^(A[i][s[i]]?v<<1:0));
  t^=v;
 }
 return t;
}
let checks=0;
for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(const p of P)for(const q of P){
 if(pol(M(M(M(U[i],p),U[j]),q))!==pol(M(M(M(V[i],p),V[j]),q)))throw Error("pair");
 checks++;
}
for(let i=0;i<3;i++)for(const p of P)if(pol(M(U[i],p))!==pol(M(V[i],p)))throw Error("one");
if(checks!==5184||(trace(M(M(U[0],C),B))^trace(M(M(V[0],C),B)))!==1)throw Error("gate");
~~~

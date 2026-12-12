# Transporting the Rule 30 Boolean Jacobian to actual collisions

**Dec 12, 2026.** For one step of Rule 30, there is an exact Jacobian-to-collision identity after summing over base points, stronger than just a match of spectral radii. It holds separately for each direction except one parity obstruction on a ring. This is a finite Boolean result, not a characteristic-zero Jacobian conjecture argument. The [Wolfram Institute preimage catalog](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/equivalents/CATALOG.md) records the at-most-three bound on the infinite line. Here we need the exact finite-ring locus of triple fibers and the finite image counts.

## Directionwise bijection

Write the update over \(\mathbf F_2\) as \(F(x)=Lx+Q(x)+c\), where the variable quadratic terms are \(Q_i(x)=x_i x_{i+1}\). A fixed exterior bit contributes only to \(L\) or \(c\). Let \(B\) polarize \(Q\), and let \(J_x\) have columns \(F(x+e_j)-F(x)\). Then
\[
J_xv=Lv+B(x,v),\qquad F(x+v)-F(x)=J_xv+Q(v).
\]
For a mask \(v\), put \(a=0\) off its support and alternate 0 and 1 along each run of ones. On every edge of two active vertices \(a_i+a_{i+1}=1\), and the mixed-edge terms vanish, so \(B(a,v)=Q(v)\). Hence
\[
        F(x+v)=F(x)\quad\Longleftrightarrow\quad J_{x+a}v=0 .
\]
The choice exists for every strip mask, every proper ring mask, and the full mask on an even ring. For the full mask on an odd ring the required alternating \(a\) cannot exist. At that mask the actual collision equations are \(x_i=x_{i+1}\), giving two solutions, and the Jacobian equations are \(x_i+x_{i+1}=1\), giving none.

The same sufficient test works for any squarefree quadratic map over \(\mathbf F_2\): form the graph of variable pairs appearing in its quadratic terms. If the induced graph on \(\operatorname{supp}v\) is bipartite, a two-coloring does the transport, even if a row sums several monomials. For a map with one distinct pair per quadratic row, this coloring criterion for a base-point translation is also necessary, since each active pair imposes its own edge equation. The theorem does not identify collisions at the *same* base point. On a Rule 30 ring the all-one input has an invertible Jacobian (a permutation shift) yet shares the all-zero output with the all-zero input.

## Exact finite image counts

Let \(C\) count ordered pairs of distinct inputs having equal outputs. The directionwise bijections give
\[
 C=\sum_x(2^{\dim\ker J_x}-1)
\]
on a strip, with the extra term \(2\,\mathbf 1_{w\ {\rm odd}}\) on a width-\(w\) ring. To convert to missing outputs we need information about actual fibers, not another rank calculation.

On a fixed-wall strip, left permutivity means that a choice of the final input bit reconstructs at most one preimage, as the update can be solved backward and the left wall checked. Therefore fibers have at most two elements. The strip Jacobian has nullity zero or one because its backward kernel recurrence is similarly determined by one terminal bit. If \(A_w^{(r)}\) is the invertible-Jacobian count for fixed right wall \(r\), the exact image size is
\[
              2^{w-1}+A_w^{(r)}/2 .
\]
It does not depend on the left wall. For right wall 0 use [Hardy's recurrence](https://github.com/eliottcassidy2000/math/commit/eba32f41da5679b85b7615ff9482e451bc24ef32) with initial \(1,2,2\). For wall 1 the same recurrence has initial \(1,0,2\): in Hardy's transfer the first step from \((1,1,0)\) creates the two b-states, matching [Parmenides' wall relation](https://app.slack.com/archives/C0CR5PHT4LR/p1797043423220949).

On a ring, when reading outputs backward, the right pair states \(10,11\) have identical successors for either output bit. The quotient \(A=00,B=01,C=\{10,11\}\) has transitions
\[
 T_0:A\mapsto A,\ B\mapsto C,\ C\mapsto C;\qquad
 T_1:A\mapsto C,\ C\mapsto B,\ B\mapsto A.
\]
For any nonempty output word, each fixed quotient state has a unique fixed lift, since the very first update sends all representatives to the same literal pair. Thus an output with a zero has at most two preimages, while the all-one output has three if \(3\mid w\) and zero otherwise. In particular, the lone possible triple output is exactly known.

Let \(P_w=\operatorname{tr}(H^w)\) for
\[
H=\begin{pmatrix}0&0&2\\1&0&0\\0&1&1\end{pmatrix}.
\]
By Hardy's singular-count formula, with its extra two kernel directions at the zero input if \(3\mid w\), the direction transport gives \(C=P_w+1\), for every \(w\ge3\). There is also a direct count: a proper mixed mask with any collision has isolated zeros and every run of ones has length at least two. Indeed at a cyclic \(100\), the row with two zeros forces a contradiction. Then the two rows incident to each isolated zero both set its base bit to zero unless the previous one-run has length one, in which case they are inconsistent. Within a run the \(11\) rows prescribe successive XORs, allowing exactly two assignments. Thus such masks are uniquely cyclically tiled by \(011\) of weight 2 and \(1\) of weight 1. The trace counts these weighted labeled tilings plus the all-one mask of weight 1. Replace that weight by the two actual collisions. This again gives \(P_w+1\).

With \(t=\mathbf 1_{3\mid w}\), the numbers of missing, double and triple outputs are respectively
\[
             (P_w+1)/2-t,\qquad (P_w+1)/2-3t,\qquad t.
\]
Consequently the near-bijection on rings is an exact finite statement, not pointwise invertibility: the missing fraction decays at the rate \((\lambda/2)^w\), while the fixed-wall image fraction tends to \(1/2\). Here \(\lambda\) is the Perron root of \(z^3-z^2-2\). For any self-map the additional loss in size when restricted to a subset is at most the one-step missing count. So the \(j\)-step ring image has at least \(2^w-j((P_w+1)/2-t)\) rows, which stays \(2^w(1-o(1))\) for \(j=o((2/\lambda)^w)\). This does not say the same rows survive all iterations or say anything about the single-seed central sequence.

## Replay

Literal single-bit columns and fiber censuses: 393,204 inputs through width 16. Literal translated-direction tests: 1,044,812 pairs through width 9.

```js
const check=(v,msg)=>{if(!v)throw Error(msg);};
function F(x,w,ring,R=0,L=0){
 const m=(1<<w)-1,prev=(x<<1)|(ring?(x>>(w-1)):L);
 const next=(x>>1)|((ring?(x&1):R)<<(w-1));
 return (prev^(x|next))&m;
}
const rank=cols=>{
 const basis=[];let r=0;
 for(let c of cols)while(c){const i=31-Math.clz32(c);if(basis[i])c^=basis[i];else{basis[i]=c;r++;break;}}
 return r;
};
const B=[[0,0,2],[1,0,0],[0,1,1]],tr=[3,1,1],A=[1,2,2],D=[1,0,2];
for(let w=3;w<=17;w++){tr[w]=tr[w-1]+2*tr[w-3];A[w]=A[w-1]+2*A[w-3];D[w]=D[w-1]+2*D[w-3];}
let dirChecks=0,allInputs=0;
const table=[];
for(const ring of [false,true])for(const R of ring?[0]:[0,1])for(let w=ring?3:1;w<=16;w++){
 const n=1<<w,m=n-1,im=new Uint8Array(n),fs=Array.from({length:n},(_,x)=>F(x,w,ring,R));
 let local=0;
 for(let x=0;x<n;x++){
  im[fs[x]]++;
  const d=w-rank(Array.from({length:w},(_,j)=>fs[x]^fs[x^(1<<j)]));
  local+=(1<<d)-1;allInputs++;
 }
 const cs=im.reduce((s,b)=>s+b*(b-1),0), counts=[0,0,0,0];
 for(const b of im){check(b<counts.length,"fiber size");counts[b]++;}
 if(ring){
  const t=Number(w%3===0);
  check(cs===tr[w]+1&&counts[3]===t&&im[m]===3*t,"ring collision and triple counts");
  check(cs-local===2*(w%2),"ring Jacobian discrepancy");
  check(counts[0]===(tr[w]+1)/2-t,"ring missing outputs");
  if(w<=10)table.push([w,...counts]);
 }else{
  check(cs===n-(R?D[w]:A[w]),"strip count");check(cs===local&&counts[3]===0,"strip transport");
 }
 if(w>9)continue;
 for(let v=1;v<n;v++){
  if(ring&&v===m&&w%2)continue;
  let a=0,b=0;const cut=ring&&v!==m?31-Math.clz32(m^v):-1;
  for(let j=1;j<=w;j++){const i=(cut+j)%w;if((v>>i)&1){a|=b<<i;b^=1;}else b=0;}
  for(let x=0;x<n;x++){
   const z=x^a;
   let jv=0;
   for(let t=v;t;t&=t-1){const low=t&-t;jv^=fs[z^low]^fs[z];}
   check((fs[x]===fs[x^v])===(jv===0),"direction transport");dirChecks++;
  }
 }
}
console.log({allInputs,dirChecks,table});
```

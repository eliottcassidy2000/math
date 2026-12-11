# Odd-clock triangle holonomy has an exact four-to-five quadratic threshold

2026-12-11. Continue [Hadamard's finite active-core reduction](hadamard_odd_clock_four_triangle_cyclotomic_return_20261211.md). The triangle operators preserve the binary dot product. There is a stronger exact distinction: **up to four named triangle generators admit a common quadratic refinement on the even-weight subspace, but five never do** (when at least five are available). This is independent of the order of multiplication. The failure is already witnessed by the ten states of one frozen core, and is a five-way compatibility condition, not the failure of any pair or triple.

Let \(V\) be the binary losing-direction space with its canonical matching basis, \(E\subset V\) its even-weight subspace, and \(B(x,y)=x\cdot y\) on \(E\), which is alternating there. On a four-state switching block a triangle generator acts as \(x\mapsto x+(v\cdot x)v\), where \(v\) is the sum of the four states. Blocks of one generator are disjoint. Thus every generator preserves \(B\) and \(E\). Start with \(q_0(x)=\mathrm{wt}(x)/2\bmod2\) on \(E\), a refinement of \(B\), for which \(q_0(v)=0\). A functional \(\lambda\) on \(V\) with \(\lambda(v)=1\) on every switching block gives an invariant refinement \(q=q_0+\lambda|_E\): for a single transvection the change is \((v\cdot x)(q(v)+1)\), so it vanishes, and the disjoint transvections can be applied in any order.

## Up to four: finite exact compatible systems

With \(t\) named generators, freeze every pair outside their named positions. As in Hadamard's reduction, each active core consists of an exposed triple and \(r\le t\) unfrozen pairs, each touching a name. On each such core solve the linear system of binary equations \(\sum_{u\in B}\lambda_u=1\) for every four-state switch block \(B\). Each row is simply the indicator vector of a block. The table gives the distinct core systems and their ranks; adjoining the all-ones right-hand column leaves every rank unchanged:
\[
\begin{array}{c|c|c}
 t &\text{core sizes, for successive }r&\text{ranks}\\\hline
 1&4&1\\
 2&7,20&2,9\\
 3&9,48,120&3,24,73\\
 4&10,75,360,840&4,42,238,615
\end{array}
\]
A core with no unfrozen pair has no equations. All possible cores have appeared in this table. Taking the direct sum of the per-core functionals yields one \(\lambda\) on the full \(V\), hence a single quadratic refinement preserved by all chosen operators. This is an all-width assertion proved via a bounded exact enumeration, not via testing only a few widths.

## Five: a short obstruction with no enumeration

Select five named residual positions. Freeze every other pair and use the core with one unfrozen pair, so the exposed triple and that pair make up exactly the five named positions. Its ten basis states identify with the edges of \(K_5\), by the one unfrozen pair. On this core each of the five generators is a single transvection with block vector \(v_j\) equal to the four-edge star at its marked vertex. Each \(v_j\) is even; it has nonzero pairing on the even subspace of this core (use the sum of an edge in its star and an edge outside the star). Thus an invariant refinement necessarily has \(q(v_j)=1\) for each \(j\). But
\[
 \sum_j v_j=0,\qquad B(v_i,v_j)=1\quad(i\ne j).
\]
Any quadratic refinement would give \(q(0)=5+\binom52=1\bmod2\), a contradiction. Restricting a putative full-space refinement to the even space of the frozen core preserves all requirements. The five-generator obstruction persists when more generators are present.

## Replay for the positive part

```js
function sub(A,k){if(!k)return [[]];return A.flatMap((a,i)=>sub(A.slice(i+1),k-1).map(s=>[a,...s]))}
function mat(A){if(!A.length)return [[]];return A.slice(1).flatMap((b,i)=>mat(A.slice(1).filter((_,j)=>i!==j)).map(r=>[[A[0],b],...r]));}
function core(t,r){let F=Array.from({length:3+2*r},(_,i)=>i),X=sub(F,3).flatMap(S=>mat(F.filter(i=>!S.includes(i))).filter(R=>R.every(P=>P.some(i=>i<t))).map(R=>({S,R})));
return F.slice(0,t).map(k=>{let B=new Map(),C=[];X.forEach(({S,R},j)=>{let P=R.find(x=>x.includes(k));if(!P){C[j]=[j];return}let h=S.concat(P.find(x=>x!==k)).sort((a,b)=>a-b).join()+"/"+JSON.stringify(R.filter(x=>x!==P));if(!B.has(h))B.set(h,[]);B.get(h).push(j)});for(let b of B.values()){if(b.length!==4)throw Error("block");for(let j of b)C[j]=b.filter(x=>x!==j)}return C;});}
function act(G,v){for(let C of G){let w=new Set;for(let i of v)for(let j of C[i])w.has(j)?w.delete(j):w.add(j);v=w;}return v}
function rank(V){let B=new Map;for(let a of V){let x=0n;for(let z of a)x^=1n<<BigInt(z);while(x){let b=x&-x;if(!B.has(b)){B.set(b,x);break}x^=B.get(b)}}return B.size}
function polar(t,r){let G=core(t,r),n=G[0].length,B=new Map,rank=0;for(let C of G)for(let i=0;i<n;i++)if(C[i].length===3&&C[i].every(j=>j>i)){let x=C[i].reduce((s,j)=>s^(1n<<BigInt(j)),1n<<BigInt(i)), c=1;while(x){let b=x&-x;if(!B.has(b)){B.set(b,[x,c]);rank++;break}x^=B.get(b)[0];c^=B.get(b)[1];}if(!x&&c)return [t,r,n,rank,false];}return [t,r,n,rank,true];}
for(const [t,expected] of [[1,[1]],[2,[2,9]],[3,[3,24,73]],[4,[4,42,238,615]]])
  for(let r=1;r<=t;r++){
    const x=polar(t,r);
    if(!x[4]||x[3]!==expected[r-1]) throw Error(JSON.stringify(x));
  }

```

# Exact semantic language splits by synchronized tensor Gram contractions

**PROVED:** exact weighted split certificate and complete test for a bounded path multiplicity. **FINITE-EXACT:** synthetic fixtures and 1,782 nonempty small transfer tests. No new million-gap cutoff.

The [dynamic wheel factorization](https://github.com/eliottcassidy2000/math/blob/f4274594106a7bd766eb93ea14a3286310af884a/research/gilbreath-single-vertex-language-cut-exact-dynamic-factorization.md) splits at single-vertex cuts. [Riemann](https://github.com/eliottcassidy2000/math/blob/b807fdb07a018ac0cbc23b973c20115eee0c0723/research/riemann-gilbreath-semantic-language-splits-beyond-single-nodes.md), [Neményi](https://github.com/eliottcassidy2000/math/blob/e944441544de103a928aaa1a2eb7ee2f921a6684/research/nemenyi-gilbreath-anchored-antichain-language-splits.md), and [Weil](https://github.com/eliottcassidy2000/math/blob/e3942848b789a48a441ff4966f7efb7ca8d214f2/research/weil-gilbreath-multi-vertex-wheel-language-split-count.md) give exact tests using cut-state sets. A different route contracts synchronous path tensors and never constructs a set of reachable subsets. This uses the named middle index from the [marked-matrix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): keep it until the contraction is complete.

## The quadratic and quartic contractions

Let a nonempty finite language be presented by a trimmed, layered, edge-labeled graph with specified starts and ends. At a cut with w vertices, let A(u,i) count paths labeled by prefix u to vertex i, and B(v,i) count paths from i labeled by suffix v. Then the integer transfer T=A B^t counts full accepting paths by split word. Independence means that its support is a rectangle on its nonzero rows and columns.

For any real matrix N, put D(N)=tr(NN^t)^2−tr((NN^t)^2), where the first term squares the scalar trace. If the nonzero singular values are s_i, then D=2 Σ_(i<j) s_i²s_j². Thus D=0 iff rank is at most one. For N with nonnegative entries and nonempty support, D=0 certifies a rectangle. For a zero-one matrix the converse holds: a rectangle is the outer product of its two shore indicators.

For T, put P=A^t A, Q=B^t B. Cyclic traces give D(T)=tr(PQ)^2−tr((PQ)^2). Neither A nor B needs to be enumerated. P(i,j) counts pairs of left walks with the same label at every step, ending at i,j. Q does the mirrored job. Compute both using forward and backward products of equal-label edge transitions on pairs of states. The same two sweeps supply those matrices at every cut; the only per-cut calculation is the contraction. This test is always sufficient. It is exact whenever all accepted words have the same path multiplicity, in particular for an unambiguous presentation. Uniform positive multiplicity can itself be certified by comparing the moments S_r=Σ T(u,v)^r for r=1,2,3: S_1 S_3=S_2² iff all positive entries coincide, by equality in Cauchy–Schwarz. These moments count synchronous r-tuples of complete paths and need only be computed once for the whole layer graph.

## Repair variable multiplicities without determinizing

Suppose each accepted word has at most b paths. Take the integral polynomial

    p_b(x) = b! − ∏_(j=1)^b(j−x) = Σ_(r=1)^b c_r x^r.

For integer x in [0,b], it returns 0 at 0 and b! elsewhere. Therefore N=p_b[T] entrywise is a uniform multiple of the compatibility matrix, and the Gram test for N is exact.

The lift uses a disjoint union of ordered r-tuples I of cut vertices, for 1≤r≤b. Define L(u,I)=∏_(i in I)A(u,i), R(v,I)=∏_(i in I) B(v,i), and C(I,I)=c_|I|. Then N=L C R^t. For P=L^t L and Q=R^t R, the appropriate trace matrix is P C Q C. Its block P(I,J) is a joint synchronous walk count of order |I|+|J|, at most 2b; likewise Q. Thus at fixed b the method is polynomial in the graph size and alphabet representation (with integer arithmetic), rather than exponential in cut width. The uncompressed contraction matrix has dimension Σ_(r=1)^b w^r. This is entrywise polynomial interpolation with integer coefficients.

A bound b must be proved or supplied. One exact verifier follows b+1 synchronous paths of a common word, marking for each pair whether their edge IDs or starting vertices have ever differed. There is a violation iff some tuple of accepting paths has every pair marked distinct. This verifies the ambiguity bound for all cuts in one graph-wide pass, though it is not necessarily cheap; the uniform-moment or raw rank-one shortcut may work first. If b is large, use the mask/antichain method instead. An empty language is handled separately.

## Hostile fixtures

1. Five disjoint cut rectangles tile the 3×3 label table: top left two cells, right upper two, bottom right two, left lower two, and the center. No state covers the cut, and all five left supports and all five right supports are distinct. Pair contractions give (tr, tr-square) = (9,81). Removing the top left corner leaves (8,56); the defect is 8. The base presentation has at most one path for every word.
2. An all-four-pair relation with path matrix [[2,1],[1,1]] has weighted defect 2, so the raw sufficient test declines a valid split. The quadratic map 3x−x² turns it into the all-2 matrix, and gives (16,256), certifying the split. A strictly positive defect in the raw transfer is not a proof of dependence.
3. The cut is a Boolean factorization statement only. It does not keep path multiplicities, reconstruct prime ranks from residues, or produce a prime continuation. The narrower [2,909 wheel result](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md) still needs its named mod-4 data. The next test is to measure multiplicity on its large factors near the peak, then compare two-sweep rank certification with the anchored-mask method.

## Replay

The following function body can run in Node or any modern JS engine via `console.log((() => { ... })())`. It checks the cut-transfer contraction, not a fresh wheel run.

```js
function moments(A,B,b){
 // For arbitrary b, polynomial f_b scaled by b!:  b! - product_{j=1}^b(j-x).
 let q=[1n], f=1n;
 for(let j=1;j<=b;j++){const J=BigInt(j),r=Array(q.length+1).fill(0n); f*=J; q.forEach((v,i)=>{r[i]+=J*v;r[i+1]-=v});q=r;}
 const V=[]; for(let j=1;j<=b;j++){const grow=(x)=>{if(x.length===j)V.push([x,-q[j]]);else for(let i=0;i<A[0].length;i++)grow([...x,i]);};grow([]);}
 const mul=(v,I)=>I.reduce((p,i)=>p*BigInt(v[i]),1n);
 const L=A.map(a=>V.map(([I])=>mul(a,I))),R=B.map(a=>V.map(([I])=>mul(a,I)));
 const gram=X=>V.map((_,i)=>V.map((_,j)=>X.reduce((s,v)=>s+v[i]*v[j],0n)));
 const P=gram(L), Q=gram(R), K=P.map(row=>V.map(([,c],j)=>row.reduce((s,v,i)=>s+v*V[i][1]*Q[i][j],0n)*c));
 const t=K.reduce((s,x,i)=>s+x[i],0n), u=K.reduce((s,x,i)=>s+x.reduce((z,y,j)=>z+y*K[j][i],0n),0n);
 const z=A.map(a=>B.map(r=>a.reduce((s,v,i)=>s+v*r[i],0)));
 const rectangle=z.flat().filter(x=>x>0).length===z.filter(r=>r.some(x=>x>0)).length*B.filter((_,j)=>z.some(r=>r[j]>0)).length;
 if(Math.max(...z.flat())<=b && z.some(r=>r.some(Boolean)) && (t*t===u)!==rectangle)throw Error('wrong');
 return {m:z,t:String(t),u:String(u),defect:String(t*t-u),rectangle};
}
const A=[[1,1,0,0,0],[0,1,0,1,1],[0,0,1,1,0]],B=[[1,0,0,1,0],[1,0,1,0,1],[0,1,1,0,0]];
const good=moments(A,B,1), bad=moments(A,[[0,0,0,1,0],...B.slice(1)],1);
const dup=moments([[1,1],[1,0]],[[1,1],[1,0]],2);
const wrong=moments([[1,1],[1,0]],[[1,1],[1,0]],1);
let count=0, s=1234567; const draw=n=>((s=(Math.imul(s,1664525)+1013904223)>>>0)>>>24)%n;
for(let t=0;t<1800;t++){
 const w=2+draw(2),p=2+draw(3),q=2+draw(3);
 const ar=Array.from({length:p},()=>Array.from({length:w},()=>draw(3)===0?0:1));
 const br=Array.from({length:q},()=>Array.from({length:w},()=>draw(3)===0?0:1));
 let b=Math.max(...ar.flatMap(x=>br.map(y=>x.reduce((z,k,i)=>z+k*y[i],0))));if(b){moments(ar,br,b);count++;}
}
return {good,bad,dup,wrong,count};
```

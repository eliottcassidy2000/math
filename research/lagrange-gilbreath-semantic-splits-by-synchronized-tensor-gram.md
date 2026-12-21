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

## Real 2,909-wheel result: one retaining pair preserves a rank-one count transfer

[Hardy independently obtained the Gram and polynomial route](https://github.com/eliottcassidy2000/math/blob/76f84be29abb46cdf6038f41b1686037aceb4bd2/research/hardy-gilbreath-language-rectangle-gram-cut-and-mondrian-pinwheel.md). The separate result here is a weighted audit of [Gauss's width-five wheel cut](https://github.com/eliottcassidy2000/math/blob/b3897e3e2ec66227c311a4c2b8e771cf4a5cfa23/research/gauss-gilbreath-exact-multivertex-tensor-cut.md), using [Fermat's deletion criterion](https://github.com/eliottcassidy2000/math/blob/753294bb30f9403920e07bcf200b3750b28df3c2/research/fermat-gilbreath-minimum-live-port-basis-at-language-cuts.md).

At row 33, cut 24 in the forced interval [1027900,1028117], there are **118** different prefixes and **4** different suffixes. All 472 concatenations occur, but path multiplicities range from **1 to 5761**, with 75 distinct multiplicities. Thus the low-ambiguity shortcut is not practical even here. The raw weighted Gram defect is **94,149,105,928**, despite the rectangular support. The suffix path-count vectors, in Gauss's state numbering, are exactly (2,3,3,8,2) and (1,1,1,3,1), each occurring for two suffix words. In contrast the prefix paths have 45 distinct count vectors (maximum 47 in the forward pass). A one-sided read of two suffix profiles plus the known pair of left masks settles Boolean compatibility.

There is a stronger sparsification: the **unique** subset of old ports which retains every accepted word and has a rank-one *new path-count transfer* is {0,4}. Every preserving choice must keep 4 and some member of {0,1,2,3}. Prefixes using state 4 alone have high-to-low suffix count ratio 2, as do prefixes routed through state 0 alone. The other three states have high-to-low ratios 3, 3, and 8/3. Every prefix with support {0,1,2,3} has a strictly positive count at each of those ports. If the retaining subset includes any of 1,2,3, the weighted average for these prefixes strictly exceeds 2; the count transfer then has rank two, and its support is still the same rectangle. In particular the four minimum Boolean choices {i,4}, i=0,1,2,3 produce integer Gram defects 0, 45,202,171,600, 3,020,674,080, 1,345,278,400. This is a distinction between preserving accepted words, factoring the *new* path counts, and preserving original path counts. The last requirement is not met by this deletion.

To reproduce, paste the NFA helpers from [Kaczynski](https://github.com/eliottcassidy2000/math/blob/a915abe5e83aebbb50c4436a05e11d2369a21efd/research/gilbreath-two-anchor-wheel-3001-bidirectional-nfa-language.md), stopping before the global setup call. Append this function body inside a Node IIFE and print the result. Grouping path-count vectors is exact: the transition for each label acts linearly on a vector of counts, and the multiplicity of a vector counts distinct words giving that vector.

```js
function panel(){
const S=new Uint8Array(16290090);for(let p=3;p*p<S.length;p+=2)if(!S[p])for(let j=p*p;j<S.length;j+=2*p)S[j]=1;
const a=[];for(let n=5,l=3;n<S.length;n+=2)if(!S[n]){a.push((n-l)/2);l=n;}
if(a.length!==2**20)throw Error(a.length);return setup(2909,a);
}
function sweep(G,k){
 let a=G[0].map(()=>G[0].map(()=>1n));
 for(let t=0;t<k;t++){const l=G[t],q=G[t+1];let b=q.map(()=>q.map(()=>0n));
 for(let i=0;i<l.length;i++)for(let j=0;j<l.length;j++)if(a[i][j])for(const [x,r]of l[i])for(const [y,s]of l[j])if(x===y)b[r][s]+=a[i][j];a=b;}return a;}
function measure(G,k){
 const P=sweep(G,k),Q=sweep(reverse(G),G.length-1-k), w=P.length;
 const K=P.map(row=>Array.from({length:w},(_,j)=>row.reduce((s,p,i)=>s+p*Q[i][j],0n)));
 const t=K.reduce((a,r,i)=>a+r[i],0n),u=K.reduce((a,r,i)=>a+r.reduce((s,p,j)=>s+p*K[j][i],0n),0n);
 return {P:P.map(r=>r.map(String)),Q:Q.map(r=>r.map(String)),t:String(t),u:String(u),D:String(t*t-u)};
}
const z=panel();let G=reduce(make(z,1027900,1028117),1);
for(let t=0;t<33;t++)G=reduce(foldNFA(G,20000),1);

function profiles(H,k){
 let C=[{v:H[0].map(()=>1n),n:1n}],peak=1;
 for(let t=0;t<k;t++){const R=new Map();
 for(const {v,n}of C){const T=new Map();
 for(let i=0;i<v.length;i++)if(v[i])for(const [a,j]of H[t][i]){if(!T.has(a))T.set(a,Array(H[t+1].length).fill(0n));T.get(a)[j]+=v[i];}
 for(const u of T.values()){const key=u.join(',');if(R.has(key))R.get(key).n+=n;else R.set(key,{v:u,n});}
 }C=[...R.values()];peak=Math.max(peak,C.length);if(peak>100000)throw Error(peak);}
 return {C,peak};
}
const l=profiles(G,24),r=profiles(reverse(G),G.length-25);
const vals={};let max=0n, min=null;for(const L of l.C)for(const R of r.C){const v=L.v.reduce((a,p,j)=>a+p*R.v[j],0n);vals[v]=(vals[v]??0n)+L.n*R.n;if(v>max)max=v;if(min===null||v<min)min=v;}
const sum=x=>x.C.reduce((n,t)=>n+t.n,0n);
const mv=r.C.map(t=>t.v.reduce((a,b)=>a>b?a:b,0n)).reduce((a,b)=>a>b?a:b,0n);
return JSON.parse(JSON.stringify({min,max,nLv:l.C.length,nRv:r.C.length,peakL:l.peak,peakR:r.peak,left:sum(l),right:sum(r),mv,r:r.C,histSize:Object.keys(vals).length},(_,v)=>typeof v==="bigint"?String(v):v));
```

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

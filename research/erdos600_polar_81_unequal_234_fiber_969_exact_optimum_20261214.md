# The 969-edge unequal polar lift is optimal over all 2–3–4 fiber assignments

The [969-edge construction](https://github.com/eliottcassidy2000/math/blob/a1ce39b2230d089c33d0362d560f27487200c716/research/erdos600_unequal_page_lift_969_edges_at_order_81_20261214.md) is not just a good assignment: **969 is optimal** for the 27-line cap-one host, total order 81, with every fiber in \(\{2,3,4\}\) and with legal optimal local page masks. This is an exact fixed-host certificate, not an unrestricted upper bound on \(F_2(81)\) or a solution to Erdős #600.

## Make the shared marks into two sets and one triangle penalty

Let \(A,B,N\) be the base vertices assigned sizes 4,2,3 respectively. The fixed total forces \(|A|=|B|=a\). Use the local maxima in increasing triple order:
\[
 (222,223,224,233,234,244,333,334,344,444)
 \longmapsto (12,14,16,18,20,24,21,25,30,36).
\]
They are the ten finite rectangle-mask values from the [local-mask enumeration](https://github.com/eliottcassidy2000/math/blob/a1ce39b2230d089c33d0362d560f27487200c716/research/erdos600_unequal_page_lift_969_edges_at_order_81_20261214.md); the crown case \(444\) also has a [direct rigidity proof](https://github.com/eliottcassidy2000/math/blob/84af02d2e2203869ff63af7b7c0d56990b944d8e/research/erdos600_four_fiber_unique_two_page_mask_36_20261214.md). Because the host is cap one, the masks for different old pages compose independently once the shared sizes are fixed.

For an old triangle with \(t\) vertices of \(A\) and \(u\) of \(N\), its edge maximum is
\[
 12+4t+2u+4\binom t2+2tu+2\binom u2
   -[t=1,u=2]-3[u=3].
\]
Each old pair is in exactly one page, and every base vertex has degree ten and lies on five pages. Summing and eliminating the complement counts gives the exact score
\[
 E_{\rm lift}=1080-20a+2e(A)+2e(B)-P,\qquad
 P=\#ANN+3\#NNN=e(N)-\#BNN .
\]
In particular \(P\ge\max(0,e(N)-\lfloor e(B,N)/2\rfloor)\). This is the triangle-level reading lost by replacing all pages with only pairs. Here \(e(A),e(B),e(N)\) are induced old-edge counts and a three-letter mark denotes its page type.

## First certify the dense extremes by the six-dimensional line ledger

Represent the old labels by \(E_i,\ 2H-\sum_{j\ne i}E_j,\ H-E_i-E_j\), with intersection form \(H^2=1,E_i^2=-1\) and \(K=-3H+\sum_i E_i\). Two distinct labels have intersection 1 exactly when adjacent. For a label \(\ell\), put \(w_\ell=\ell+K/3\). On \(K^\perp\) the negative of the intersection form is positive definite (by Cauchy on the six \(E_i\) coordinates). Thus for any set \(X\) of \(x\) labels,
\[
 \left\|\sum_{\ell\in X}w_\ell\right\|^2=x+x^2/3-2e(X).
\]
For disjoint \(X,Y\), their sum vectors have pairing \(xy/3-e(X,Y)\). All 27 weights sum to zero, directly from the displayed line labels. Therefore \(E_{\rm lift}\le1080-18a+2a^2/3\), excluding every \(a\ge10\).

At \(a=9\) this upper envelope is 972, and the two marked norm squares are nonnegative even integers. If their sum is at least four, the score is at most 968. Otherwise at least one weight sum is zero, so the norm square of the \(N\)-sum is the sum of the two squared norms, at most two. Hence \(e(N)\ge17\) and \(e(B,N)\le29\). This gives \(P\ge3\); if the norm sum is two it gives score at most 967. If both sums vanish, \(e(N)=18,e(B,N)=27\), giving \(P\ge5\) and the same upper bound of 967. Thus only \(a\le8\) needs the finite verifier.

## Complete small-extreme census

The certificate first orbits \(A\) under the five coordinate transpositions and reflection in \(H-E_1-E_2-E_3\). It checks these six permutations actually preserve adjacency; no assumption about the order or completeness of the automorphism group is needed. Then it enumerates every disjoint equally sized \(B\) for each representative, rejecting only by the exact lower bound on \(P\) before measuring the true page penalty. These are the key audit counts:

| \(a\) | Representatives for \(A\) | \(B\)-choices examined | Choices needing exact penalty |
|---:|---:|---:|---:|
| 0 | 1 | 1 | 0 |
| 1 | 1 | 26 | 0 |
| 2 | 2 | 600 | 0 |
| 3 | 4 | 8,096 | 0 |
| 4 | 8 | 70,840 | 0 |
| 5 | 18 | 474,012 | 210 |
| 6 | 39 | 2,116,296 | 8,330 |
| 7 | 73 | 5,658,960 | 70,409 |
| 8 | 135 | 10,203,570 | 84,484 |

No exact score exceeds 969. The published 969 witness already has expanded legal masks and \(a=7\). In particular the nearby stronger local comparison ratio \(36/27=4/3\) on four equal fibers does not itself optimize the unequal order-81 assignment, and none of these fixed-host results compares unrestricted extrema.

```js
// Pass console.log as report to see the audit rows.
const certify = (report) => {
const V=[...Array.from({length:6},(_,i)=>[0,i]),...Array.from({length:6},(_,i)=>[1,i])];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push([2,i,j]);const link=([a,i,j],[b,k,l])=>a===2&&b===2?(i!==k&&i!==l&&j!==k&&j!==l):a===2?(k===i||k===j):b===2?(i===k||i===l):a!==b&&i!==k;
const masks=V.map((v,i)=>V.reduce((m,w,j)=>m|(i!==j&&link(v,w)?1<<j:0),0));const L=V.map(([a,i,j])=>{const v=Array(7).fill(a===1?-1:0);v[0]=[0,2,1][a];if(a===0)v[i+1]=1;if(a===1)v[i+1]=0;if(a===2){v[i+1]=-1;v[j+1]=-1;}return v;});const R=[1,-1,-1,-1,0,0,0];const refl=L.map(x=>{const k=x[0]-x.slice(1,4).reduce((s,t,i)=>s+t*R[i+1],0);const y=x.map((u,i)=>u+k*R[i]);return L.findIndex(z=>z.join()==y.join());});const G0=Array.from({length:5},(_,i)=>V.map(([a,j,k])=>{const p=x=>x===i?i+1:x===i+1?i:x;return V.findIndex(([b,u,v])=>a===b&&(a!==2?u===p(j):u===Math.min(p(j),p(k))&&v===Math.max(p(j),p(k))));}));const G=[...G0,refl];for(const p of G){if(new Set(p).size!==27||p.includes(-1))throw Error("perm");for(let i=0;i<27;i++)for(let j=0;j<i;j++)if((masks[i]>>j&1)!==(masks[p[i]]>>p[j]&1))throw Error("aut");}
const prep=(p,i,n)=>{const a=new Int32Array(1<<n);for(let s=1;s<a.length;s++){const b=s&-s; a[s]=a[s^b]|1<<p[i+31-Math.clz32(b)];}return a;};const T=G.map(p=>[prep(p,0,13),prep(p,13,14)]);const seen=new Uint8Array(1<<24),Q=new Int32Array(60000);const has=s=>seen[s>>>3]>>(s&7)&1, put=s=>seen[s>>>3]|=1<<(s&7);function orbit(s){Q[0]=s;let m=1;put(s);for(let i=0;i<m;i++)for(const [a,b] of T){const x=a[Q[i]&8191]|b[Q[i]>>>13];if(!has(x)){put(x);if(m===Q.length)throw Error("limit");Q[m++]=x;}}return m;}
const all=(1<<27)-1, page=[];for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)if(masks[i]>>j&1)for(let k=j+1;k<27;k++)if((masks[i]&masks[j])>>k&1)page.push((1<<i)|(1<<j)|(1<<k));const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const hits=[];let best=969,bA=0,bB=0;const rows=[];for(let a=0;a<=8;a++){let nOrb=0,mOrb=0,leaf=0,exp=0,local=0;function evalA(A){nOrb++;mOrb=Math.max(mOrb,orbit(A));let ea=0;const X=[],AS=[];for(let i=0;i<27;i++){if(A>>i&1)ea+=pc(masks[i]&A);else{X.push(i);AS.push(pc(masks[i]&A));}}ea/=2;const base=1080-20*a+2*ea;
function rec(i,k,B,eb,ab){if(!k){leaf++;const en=135-20*a+ea+eb+ab,BN=10*a-2*eb-ab;const ub=base+2*eb-Math.max(0,en-(BN>>1));if(ub<best)return;const N=all^(A|B);let pen=0;for(const p of page){const t=pc(p&N);if(t===3)pen+=3;else if(t===2&&(p&A))pen++;}exp++; const score=base+2*eb-pen;local=Math.max(local,score);if(score===969)hits.push([A,B]);if(score>best){best=score;bA=A;bB=B;}return;}for(let j=i;j<=X.length-k;j++)rec(j+1,k-1,B|1<<X[j],eb+pc(masks[X[j]]&B),ab+AS[j]);}
rec(0,a,0,0,0);}
if(a===0)evalA(0);else for(let x=(1<<a)-1;x<=all;){if(!has(x))evalA(x);const c=x&-x,r=x+c;x=r|(((r^x)>>>2)/c|0);}rows.push([a,nOrb,mOrb,leaf,exp,local,best]);report(rows.at(-1));}return {rows,best,bA,bB,G,hits};
};
const result=certify(console.log);
if(result.best!==969 || result.rows[8][1]!==135)throw Error("certificate mismatch");
```

Archive transfers: the [continuation map's marked comparison discipline](https://github.com/eliottcassidy2000/math/blob/cb0bce5556561d0ee35af2615ba93dd8c8f4e979/05-knowledge/results/research_continuation_map_20261208.md) keeps a conclusion on the carrier where it is certified; [the \(p^2qr\) aliquot ledger](https://github.com/eliottcassidy2000/math/blob/cb0bce5556561d0ee35af2615ba93dd8c8f4e979/05-knowledge/results/aliquot_220_820_log_zeta_four_layers_20261209.md) suggests stripping the first two additive layers before evaluating the joint correction; the [Petersen cardinality dictionaries](https://github.com/eliottcassidy2000/math/blob/cb0bce5556561d0ee35af2615ba93dd8c8f4e979/05-knowledge/results/cardinality_bridges_20261018m.md) distinguish a real labeling map from a matching count. Here the maps are actual line reflections, the correction is a page penalty, and only that penalty needs full triangle data after the norm bounds.

### Rigidity of the size assignment

The optimum is unique up to automorphisms of this old host **as a fiber-size assignment**. The verifier yields just two attaining \(B\)'s after taking one representative for \(A\). Both are in the same orbit under the six displayed permutations. The orbit has **12,960 labeled assignments**, with seven fibers of each extreme size and thirteen size-three fibers. This does not assert uniqueness of each local page mask used at those sizes. Append this check in the same scope as the preceding \(\texttt{result}\):

```js
function permute(m,p){
 let y=0;
 for(;m;){const bit=m&-m;m^=bit;y|=1<<p[31-Math.clz32(bit)];}
 return y;
}
const O=new Set(), Q=[result.hits[0]];
const key=(a,b)=>a+":"+b;
O.add(key(...Q[0]));
for(let i=0;i<Q.length;i++)for(const p of result.G){
 const [a,b]=Q[i],x=permute(a,p),y=permute(b,p),K=key(x,y);
 if(!O.has(K)){O.add(K);Q.push([x,y]);}
}
if(result.hits.length!==2 || O.size!==12960 ||
   result.hits.some(t=>!O.has(key(...t)))) throw Error("assignment rigidity");
```

### The page split is rigid; the local masks are not

For a fixed optimal size assignment, the following are the **labeled** counts of optimal local masks. In every row all masks attaining the edge optimum have the same triangle count. Thus the global split into one- and two-page edges is forced even though the physical masks are not.

| Triple sizes | Old-page frequency | Local edges | Local triangles | Labeled local masks |
|---|---:|---:|---:|---:|
| 222 | 2 | 12 | 8 | 1 |
| 224 | 2 | 16 | 8 | 36 |
| 233 | 18 | 18 | 12 | 6 |
| 234 | 6 | 20 | 12 | 162 |
| 244 | 1 | 24 | 16 | 90 |
| 334 | 7 | 25 | 14 | 432 |
| 344 | 9 | 30 | 18 | 576 |

To reproduce the finite tally, use the original local rectangle search, but retain all leaves of the known maximal edge count rather than just one maximum. For a row-column canonical B–C block, count its distinct labeled images under independent row and column permutations. At a leaf of the A-rectangle search, multiply this orbit size by \(a!/\prod_j m_j!\), with \(m_j\) the multiplicities of equal rectangles (including the empty rectangle). The sum of rectangle edge counts is the number of triangles at that leaf. Tally by this triangle number. This multiplication is necessary because local A rows and B–C labels are marked; it does not claim the masks are pairwise non-isomorphic. Every graph is counted exactly once in the canonical B–C class and its corresponding labeled A rows.

The global triangle count is 596. Since \(e_1+e_2=969\) and \(e_1+2e_2=3\cdot596\), every optimal lift in this size family has **150 one-page edges and 819 two-page edges**, not merely the first construction. The number of optimal labeled masks on a fixed size assignment is
\[
 36^2\,6^{18}\,162^6\,90\,432^7\,576^9=5\cdot2^{111}3^{87}.
\]
This factorization is valid because each old edge has a unique old page, so local prescriptions determine disjoint new edge sets and cannot create triangles across different old pages. If host labels and within-fiber labels are retained, multiplying by 12,960 gives \(25\cdot2^{116}3^{91}\) across the entire optimal family. This last count does not quotient the lifts by graph isomorphism.

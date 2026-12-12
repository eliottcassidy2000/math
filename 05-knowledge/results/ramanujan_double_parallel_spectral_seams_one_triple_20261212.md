# A doubled spectral seam costs at most one extra read

[Fermat's simple-seam rule](https://github.com/eliottcassidy2000/math/commit/558b1a53c5f426a04971cbe547a79af4cb1c06f9) reconstructs every coefficient of a marked spectral pencil from its baseline, singleton and incident-pair readings. For a loopless module multigraph of **maximum edge multiplicity two**, the full pencil is still recoverable: add **at most one triple reading per doubled bundle**. This works with repeated physical terminals, cycles, and independent squared contact colors over an even finite field. A literal two-parallel-plus-tail network shows a triple can be necessary.

## Measurements and reconstruction

Use the same matrices, contact variables and rational reconstruction field F_q(t) as in the simple-seam rule. Let c_S be the coefficient selected by seam set S, b=c_∅, and define the normalized coefficient

    H(S)= b^(|S|−1) c_S / ∏_(e∈S) c_e,        H(∅)=1.

For u a module, let k^u_(ef) be the squared off-diagonal resolvent entry divided by the product of the two diagonal responses. Its physical port labels are those of e,f at u. Write D^u_(ef)=1+k^u_(ef) for the two-port normalized minor. The usual single-module principal-minor identity [Holtz–Sturmfels, p. 1](https://arxiv.org/pdf/math/0604374) identifies the squared pair interaction; here the ambiguity is that a parallel pair makes the measurement see *two* such minors multiplied together. Reversed long cycles cancel, yielding Fermat's product over local matching sums. The factorization still holds for parallel module edges: actual transpositions may be physically distinct, and any repeated physical terminal gives a zero coefficient. If two marked edges are the identical physical edge, its squared matrix entry is the sum of their squared colors, so it cannot contribute their product; this is the same repeated-port case.

For edges sharing exactly one module, the known pair measurement gives its local k value. For a doubled bundle {e,f} between u,v put h=H({e,f})=D_u D_v; the two factors are initially unknown. Proceed as follows:

1. If h=0, no further reading is needed. Over F_q(t), a repeated terminal is the only cause of zero: when the terminals differ the complementary minor numerator is monic. Every coefficient using both edges is therefore identically zero. Terminal reuse at one end need not be located.
2. For h≠0, look for a third seam g incident to u but not v with known asymmetry A=k^u_(eg)+k^u_(fg)≠0, or exchange u,v. Use one triple measurement of {e,f,g}. Directly from the local matching sum,
   
       H({e,f,g})=(D_u+A)D_v=h+A D_v .
   
   This recovers D_v and then D_u=h/D_v. The zero, singleton and pair coefficients required to extract the triple coefficient are already known; for disjoint pairs their normalized value is 1. A third seam touches at most one endpoint of the bundle, since the maximum multiplicity is two.
3. Otherwise both ends are symmetric with respect to e,f: every other incident seam sees the same interaction with those two incidences. Whenever both e,f are active, swap them in any local matching using at least one external mate. The matching changes but its weight does not, so these terms all cancel in characteristic two. The remaining matchings give the factor D_u times the matching sum without e,f, and similarly at v. Only h matters. One may fill in formal values D_u=1,D_v=h, which need not come from actual matrices but give the same coefficients. If either e or f is absent, these assignments are not used.

These steps reconstruct the local matching factors or remove the sets whose coefficient is zero. The reconstruction remains valid simultaneously across many doubled bundles: each cancellation only exchanges the incidences of its own bundle and leaves all couplings to external seams unchanged. In particular it does not infer the physical matrices. This is an adaptive bank: after measuring all incident pairs, choose one asymmetrical neighbor only for a nonzero exposed bundle. The total number of readings is at most 1+|E| plus the number of distinct incident pairs plus the number of doubled bundles.

## Pair data alone can fail already at multiplicity two

Use three modules of physical sizes 6,4,2 and seams (0,6), (2,8), (4,10), the first two parallel at the module level. Each port is the first vertex of a two-vertex block. A knob between two port blocks fills all four cross entries with 1 (and transposes them back). All diagonal blocks vanish; local C²=0 and the normal interaction at an active knob is g=t⁻². On both boards put a knob between the left ports of the first and third seams. Put the internal knob for the first two seams on the left in board A, and on the right in B. Both have identical baseline, singles and pairs. The triple's normalized values are (1+g+g)·1 and (1+g)²; the physical coefficients differ by t². A disjoint union makes copies of this ambiguity independent across separate doubled bundles for any probing policy confined to at most three active seams.

## Archive and replay

The [archived multiplication-mask shell split](https://github.com/eliottcassidy2000/math/commit/fc62c768783f81bde135465012e4b217d68bc627) separates actual zero from the invertible parts before removing unit labels. Here monicity separates the physically dead bundles first; dividing by an accidentally zero numerical evaluation is invalid. The common invariant is the normalized coefficient, the lost information is how a two-port factor is assigned to its left or right module, and the extra witness is a single asymmetric third seam. This is a literal marked finite cross-cut result, not a statement about unlabeled A000568 or an absolute shtuka. The next question is whether larger parallel bundles admit a comparable bound depending only on their multiplicity.

The JS below compares 43,767 raw determinant coefficients against the reconstruction, including 361 triple reads, 474 zero bundles and 6 fully silent nonzero bundles across 467 usable evaluations. It skips accidental numerical zeros; the theorem operates over the rational function field. The 12-vertex witness is also checked at all 16 field elements, more than the polynomial degree.

```js
const mul=(x,y)=>{let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&16)x^=19}return z};
const M=Array.from({length:16},(_,x)=>Array.from({length:16},(_,y)=>mul(x,y))),iv=M.map(row=>row.indexOf(1));
function det(A,t){
 const C=A.map((r,i)=>r.map((x,j)=>x^(i===j?t:0)));let v=1;
 for(let i=0;i<C.length;i++){
  let j=i;while(j<C.length&&!C[j][i])j++;if(j===C.length)return 0;
  [C[i],C[j]]=[C[j],C[i]];const x=C[i][i];v=M[v][x];
  for(let k=i+1;k<C.length;k++){const y=M[C[k][i]][iv[x]];for(let l=i+1;l<C.length;l++)C[k][l]^=M[y][C[i][l]]}
 }
 return v;
}
function coeff(A,edges,t){
 const P=[];
 for(let s=0;s<1<<edges.length;s++){
  const B=A.map(r=>r.slice());
  edges.forEach(([i,j],e)=>{if(s>>e&1){B[i][j]^=1;B[j][i]^=1}});
  P.push(det(B,t));
 }
 for(let e=0;e<edges.length;e++)for(let s=0;s<P.length;s++)if(s>>e&1)P[s]^=P[s^(1<<e)];
 return P;
}
function reconstruct(A,ends,edge,t,stats){
 const P=coeff(A,edge,t),n=edge.length,b=P[0];
 if(!b||ends.some((_,i)=>!P[1<<i]))return;
 const H=Array.from({length:4},()=>Array.from({length:n},()=>new Uint8Array(n)));
 const fixed=[], bundle=[];
 function ratio(S){let c=P[S],k=0;
  for(let i=0;i<n;i++)if(S>>i&1){if(k++)c=M[c][b];c=M[c][iv[P[1<<i]]];}
  return c;
 }
 for(let e=0;e<n;e++)for(let f=e+1;f<n;f++){
  const Z=[...ends[e]].filter(v=>ends[f].includes(v));
  if(Z.length===1)H[Z[0]][e][f]=H[Z[0]][f][e]=ratio((1<<e)|(1<<f))^1;
  if(Z.length===2)bundle.push([e,f,Z,ratio((1<<e)|(1<<f))]);
 }
 let nreads=0, zeros=0,silent=0;
 for(const [e,f,V,p] of bundle){
  const coreRepeat=edge[e].some(x=>edge[f].includes(x));
  if(!p&&!coreRepeat)return; // accidental zero at this evaluation, not identically zero.
  if(!p){fixed.push((1<<e)|(1<<f));zeros++;continue}
  let split=false;
  for(let i=0;i<2&&!split;i++){
   const u=V[i],v=V[1-i],j=ends.findIndex((w,g)=>g!==e&&g!==f&&w.includes(u)&&(H[u][e][g]^H[u][f][g]));
   if(j<0)continue;
   const a=H[u][e][j]^H[u][f][j],y=M[ratio((1<<e)|(1<<f)|(1<<j))^p][iv[a]];
   if(!y)throw Error("root factor zero");
   H[u][e][f]=H[u][f][e]=M[p][iv[y]]^1;
   H[v][e][f]=H[v][f][e]=y^1;split=true;nreads++;
  }
  if(!split){H[V[1]][e][f]=H[V[1]][f][e]=p^1;silent++}
 }
 function matching(L,v){
  if(!L.length)return 1;
  let r=matching(L.slice(1),v);
  for(let i=1;i<L.length;i++)r^=M[H[v][L[0]][L[i]]][matching(L.slice(1,i).concat(L.slice(i+1)),v)];
  return r;
 }
 for(let S=1;S<P.length;S++){
  let z=b;
  if(fixed.some(B=>(S&B)===B))z=0;
  else{
   const active=ends.map((_,i)=>i).filter(i=>S>>i&1);
   for(const e of active)z=M[z][M[P[1<<e]][iv[b]]];
   for(let v=0;v<4;v++)z=M[z][matching(active.filter(e=>ends[e].includes(v)),v)];
  }
  if(z!==P[S])throw Error(JSON.stringify({S,z,p:P[S],edge,ends,t}));
 }
 stats.accepted++;stats.coeff+=P.length;stats.triples+=nreads;stats.zeros+=zeros;stats.silent+=silent;
}
const zero=n=>Array.from({length:n},()=>Array(n).fill(0));
function run(){
 let seed=17317;const rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>13)%n;
 const stats={accepted:0,coeff:0,triples:0,zeros:0,silent:0};
 for(let tr=0;tr<760;tr++){
  const A=zero(12),ends=[],E=[];
  for(let v=0;v<4;v++)for(let a=3*v;a<3*v+3;a++)for(let b=a;b<3*v+3;b++)A[a][b]=A[b][a]=rnd(tr%2?16:2);
  for(let v=0;v<4;v++)for(let u=0;u<v;u++){
   let m=rnd(3);if(ends.length+m>8)m=8-ends.length;
   while(m--){ends.push([u,v]);E.push([3*u+rnd(3),3*v+rnd(3)])}
  }
  reconstruct(A,ends,E,1+rnd(15),stats)
 }
 const E=[[0,6],[2,8],[4,10]];
 const A=zero(12),B=zero(12);
 function knob(C,i,j){for(let a=0;a<2;a++)for(let b=0;b<2;b++)C[i+a][j+b]=C[j+b][i+a]=1}
 knob(A,0,2);knob(B,6,8);knob(A,0,4);knob(B,0,4);
 for(let t=0;t<16;t++){
  const a=coeff(A,E,t),b=coeff(B,E,t);
  for(let s=0;s<7;s++)if(a[s]!==b[s])throw Error("lower disagreement");
  if((a[7]^b[7])!==M[t][t])throw Error("witness");
 }
 return stats;
}
console.log(run());
```

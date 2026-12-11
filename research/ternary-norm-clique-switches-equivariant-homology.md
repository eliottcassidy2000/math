# The 13,120 clique switches on ternary norm homology

[Heraclitus's clique-switch description](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_ternary_norm_graph_full_automorphisms_and_clique_switches_20261211.md) and [Nemenyi's automorphism theorem](https://github.com/eliottcassidy2000/math/commit/f3866e582bde830ab4865c78ca87dfddbfa9bd33) give the full group \(G=C_{820}\rtimes\langle3,-1\rangle\) on the marked ternary graph. This note calculates its **exact homology character** on the [square model of the clique complex](https://github.com/eliottcassidy2000/math/commit/ba93fd545f6818b061c626e73ac540812628b412), whose integral Betti numbers are \(1,1440,1644\) with no torsion.

| Symmetry used in the quotient | Rational \(b_1\) | Rational \(b_2\) |
|---|---:|---:|
| Translations only | 6 | 6 |
| Translations and inversion | 0 | 6 |
| Translations and Frobenius (line-preserving subgroup) | 0 | 1 |
| Full automorphism group | 0 | 1 |

Inversion therefore kills *all* translation-invariant one-dimensional homology and fixes *all* translation-invariant two-dimensional homology. The full action on unquotiented \(H_2\) is faithful. The rational quotient result does not assert a homotopy sphere or identify the fundamental group.

## Cells and orientation under switching

Square columns are indexed by the 12 nonspread unoriented edge shifts \(a\) with \(0<a<410\) and cyclic translates. Their orientation follows the first edge and the order (line tetrahedron, independent tetrahedron) of the two centers. Under multiplier \(m\), put \(b=ma\bmod820\). If \(b>410\), replace \(b\) by \(820-b\), translate the base by the original \(b\), and flip the sign. Multiply the sign by \(-1\) again if \(m\in-\langle3\rangle\), since inversion switches the two centers. A port edge is always oriented toward its center, so carries no sign under a switch. This agrees with the square boundary, checked exactly on the 12 columns for every multiplier. The square-model equivalence is equivariant: the two colored pieces may be exchanged, in which case their double mapping cylinder is reflected across its middle. The stars, edge paths, and collapsed intervals are defined by simplex centers and endpoints.

For traces in \(C_0,C_1,C_2\), count each fixed oriented cell with its sign. A free cyclic cell orbit has an address in \(\mathbb Z/820\), and if its own orbit is preserved, a cell at address \(x\) is fixed iff
\[
(m-1)x=-(g+d)
\]
where \(g\) is the translation in the automorphism and \(d\) is the shift of the representative. The spread centers instead use \(\mathbb Z/205\). Their star ports are indexed by the original vertices, because each vertex has exactly one spread tetrahedron. This yields the cellular Lefschetz identity
\[
\operatorname{Tr}H_1=1+\operatorname{Tr}H_2-\operatorname{Tr}C_0+\operatorname{Tr}C_1-\operatorname{Tr}C_2.
\]

## Exact character, not just a rank modulo a prime

Use the splitting field \(\mathbb F_{12301}\), where \(820\mid12300\). In character \(j\) of the translation group, the signed square boundary is the 16-by-12 Laurent matrix with \(t\) replaced by \(\omega^j\). Its kernel has dimension 6 at \(j=0\) and 2 otherwise. A multiplier contributes to the trace on this direct sum only for \(j\) with \((m-1)j=0\bmod820\). For each such \(j\), apply the signed monomial action on square columns to a kernel basis with distinguished free coordinates. The coefficient back at the same free coordinate is the diagonal term. The affine translation \(g\) multiplies the result by \(\omega^{jg}\).

These traces determine the **integral** character. The earlier integral computation proves base change for \(H_2\) (the boundary image is primitive). Every \(H_2\) matrix over \(\mathbb Z\) has integer trace of absolute value at most 1644, because every group element has finite order. The reduction modulo 12301 therefore singles out exactly one such integer. The check of faithfulness tests every one of the 13,119 nonidentity elements: none has trace 1644. A finite-order operator has full trace only if all eigenvalues equal one.

On the translation-invariant spaces, the traces for even powers of 3 and their inversions are as follows; all odd powers and their inversions have trace zero.

| Multiplier | \(\operatorname{Tr}H_1^{C_{820}}\) | \(\operatorname{Tr}H_2^{C_{820}}\) |
|---|---:|---:|
| \(1\) | 6 | 6 |
| \(9\) | -2 | 2 |
| \(81\) | -2 | -2 |
| \(729\) | -2 | 2 |
| \(-1\) | -6 | 6 |
| \(-9\) | 2 | 2 |
| \(-81\) | 2 | -2 |
| \(-729\) | 2 | 2 |

Taking the trace average projects onto invariants, giving the quotient table. For rational homology of the quotient one can barycentrically subdivide so all cell stabilizers fix cells pointwise. The quotient chains are coinvariants of the subdivided chains; over \(\mathbb Q\), averaging identifies these with invariants and is exact. No claim about integral quotient torsion follows from this averaging.

## Exact replay

The replay constructs the signed columns, checks equivariance, and returns traces and the invariant dimensions over all 13,120 elements. \(\operatorname{Tr}H_i^{C_{820}}(m)\) is calculated as the average over translations in the coset of \(m\).

```js
(() => {
const n=820,S=[1,3,9,10,27,30,81,90,91,205,243,270,273,410,547,550,577,615,729,730,739,790,793,810,811,817,819],mod=x=>(x%n+n)%n;
const T=[[1,10,91],[1,730,811],[9,10,739],[9,90,819],[81,90,91],[81,810,811],[729,730,739],[729,810,819]];
const key=t=>t.slice().sort((a,b)=>a-b).join(",");
const tt=[...T,...T.map(t=>t.map(x=>x*3%n)),[205,410,615]].map((t,i)=>({t:[0,...t].sort((a,b)=>a-b),color:i===16?2:Number(![0,3,5,6].includes(i%8))}));
const rep=[],wMap=new Map();
for(const {t,color} of tt) {
 const a=key(t);if(wMap.has(a)){if(rep[wMap.get(a)[0]].color!==color)throw Error("color");continue;}
 const j=rep.length;rep.push({t,color});
 for(let g=0;g<n;g++){
  const k=key(t.map(x=>mod(x+g)));if(!wMap.has(k))wMap.set(k,[j,g]);
 }
}
const rows=rep.flatMap(({t,color},i)=>color===2?[]:t.map((a,j)=>[i,j]));
const edges=S.filter(a=>a<410&&a!==205);
const terms=edges.map(a=>{
 const pair=tt.filter(({t})=>t.includes(a)).sort((x,y)=>x.color-y.color);
 if(pair.length!==2||pair[0].color!==0||pair[1].color!==1)throw Error("edge star");
 return pair.flatMap(({t},j)=>{
  const [i,b]=wMap.get(key(t)),r=rep[i].t;
  return [0,a].map((v,h)=>[rows.findIndex(([k,o])=>k===i&&r[o]===mod(v-b)),b,((-1)**(j+h))]);
 });
});
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;},prime=p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;};
let p=8201;while(!prime(p))p+=n;
const mm=x=>(x%p+p)%p, pow=(a,e)=>{let r=1;while(e){if(e&1)r=r*a%p;a=a*a%p;e>>=1;}return r;};
let a=2;while([2,5,41].some(q=>pow(pow(a,(p-1)/n),n/q)===1))a++;
const root=pow(a,(p-1)/n),W=Array.from({length:n},(_,j)=>pow(root,j));
const bases=[];
for(let j=0;j<n;j++){
 const M=Array.from({length:rows.length},()=>Array(12).fill(0));
 terms.forEach((q,c)=>q.forEach(([r,t,s])=>{M[r][c]=mm(M[r][c]+s*W[t*j%n]);}));
 let r=0,P=[];for(let i=0;i<12;i++){
  const k=M.findIndex((V,k)=>k>=r&&V[i]);if(k<0)continue;
  [M[r],M[k]]=[M[k],M[r]];const u=pow(M[r][i],p-2);M[r]=M[r].map(x=>x*u%p);
  for(let k=0;k<M.length;k++)if(k!==r&&M[k][i]){const a=M[k][i];M[k]=M[k].map((x,m)=>mm(x-a*M[r][m]));}
  P.push(i);r++;
 }
 const F=Array.from({length:12},(_,i)=>i).filter(i=>!P.includes(i));
 if(F.length!==(j===0?6:2))throw Error("kernel");
 bases.push(F.map(f=>[f,Array.from({length:12},(_,i)=>i===f?1:P.includes(i)?mm(-M[P.indexOf(i)][f]):0)]));
}
let ms=[];for(let a=1;!ms.includes(a);a=a*3%n)ms.push(a);const m0=ms.slice();ms=ms.concat(ms.map(a=>mod(-a)));
const traces=[],zeroModes=[];
let totG=[0,0,0],totGeom=[0,0,0],totInv=[0,0,0];
let faith=true;
for(const m of ms){
 const table=edges.map(a=>{
  const b=m*a%n, rev=b>410;
  const repIndex=edges.indexOf(rev?n-b:b);if(repIndex<0)throw Error("edge image");
  return [repIndex,rev?b:0,(rev?-1:1)*(m0.includes(m)?1:-1)];
 });
 const sm=rep.map(({t})=>wMap.get(key(t.map(a=>a*m%n))));
 const sig=L=>L.map(([r,b,s])=>[r,mod(b),s].join(",")).sort().join(";");
 terms.forEach((col,i)=>{
  const [j,d,sgn]=table[i];
  const image=col.map(([r,b,s])=>{
   const [k,o]=rows[r],[kk,shift]=sm[k],v=mod(m*rep[k].t[o]-shift);
   const target=rows.findIndex(([u,w])=>u===kk&&rep[u].t[w]===v);
   if(target<0)throw Error("transformed port");
   return [target,m*b+shift,s];
  });
  if(sig(image)!==sig(terms[j].map(([r,b,s])=>[r,b+d,s*sgn])))throw Error("chain map");
 });
 const len=rep.map(({color})=>color===2?205:n);
 const fix=(m,g,d,L)=>{const D=gcd(mod(m-1),L);return (g+d)%D===0?D:0;};
 const byJ=Array(n).fill(0);
 for(let j=0;j<n;j++)if(mod((m-1)*j)===0){
  for(const [f,K] of bases[j])for(let i=0;i<12;i++){
   const [u,d,s]=table[i];if(u===f)byJ[j]=mm(byJ[j]+s*K[i]*W[d*j%n]);
  }
 }
 let v1=0,v2=0;
 for(let g=0;g<n;g++){
  const h2=mm(byJ.reduce((s,x,j)=>s+x*W[g*j%n],0));
  const T2=h2>p/2?h2-p:h2;
  let C0=fix(m,g,0,n),C1=0,C2=0;
  rep.forEach(({t},i)=>{
   const [j,d]=sm[i];if(i!==j)return;
   C0+=fix(m,g,d,len[i]);
   if(len[i]===205)C1+=fix(m,g,0,n);else for(const a of t)if(mod(m*a-d)===a)C1+=fix(m,g,d,n);
  });
  table.forEach(([j,d,s],i)=>{if(i===j)C2+=s*fix(m,g,d,n);});
  const T1=1+T2-C0+C1-C2;
  if(Math.abs(T1)>1440||Math.abs(T2)>1644)throw Error(JSON.stringify({m,g,T1,T2,C0,C1,C2}));
  if(m!==1||g!==0)faith&&=T2!==1644;
  if(g===0)traces.push([m,T1,T2]);v1+=T1;v2+=T2;
  if((m===1||m===819)){totInv[0]+=T1;totInv[1]+=T2;totInv[2]++;}
  if(m0.includes(m)){totGeom[0]+=T1;totGeom[1]+=T2;totGeom[2]++;}
  totG[0]+=T1;totG[1]+=T2;totG[2]++;
 }
 zeroModes.push([m,v1/n,v2/n]);
}
const dims=x=>x.slice(0,2).map(y=>y/x[2]);
const quot=[dims(totInv),dims(totGeom),dims(totG)];if(!faith||JSON.stringify(quot)!=='[[0,6],[0,1],[0,1]]')throw Error('quotient check');return {p,traces,zeroModes,faith,quot};
})()
```

## Archive bridges

- [Cayley changes of frame](https://github.com/eliottcassidy2000/math/commit/76f7dc37a58552ec1576a4f987c2b6b216ba73af): the multiplier changes the tetrahedral mark as well as the vertex index. The two orientation signs are separately needed to obtain the correct chain action.
- [Hypercube edge-resolution orbits](https://github.com/eliottcassidy2000/math/commit/550922e28cfd1d1aa322670790fbf69cb1e7483c): count fixed addresses using the orbit modulus rather than scanning all individual cells; the spread center and its ports have different moduli.
- [Square-filtered summand graph](https://github.com/eliottcassidy2000/math/commit/af69585560b57bc25e998cfab6e972edd2d2a94c): the parity test belongs to the constructed object. Here a graph automorphism may preserve an edge while reversing its attached square; unsigned Burnside counts cannot compute the homology character.

The binary cubic adjacency Smith factors and the ternary graph's 41-primary critical group are distinct invariants. Neither is torsion in the homology of this clique complex.

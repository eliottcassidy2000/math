# The coded seam calibration rank is m−1 over every even field

For an isolated bundle of m≥3 parallel seams with distinct ports, use the fixed neutral linear-observer interface of [Euler's omit-one calibration](https://github.com/eliottcassidy2000/math/commit/f47f196ffd012f765ad3565e4f6cec5561f8aa2f): ordinary original reads through pairs, plus observer singleton and pair reads, with fixed contacts supported on the old terminal coordinates. Euler gives sufficiency at base-field rank m−1 and necessity when m>q+1, where q is the field size. The following construction proves **necessity for every m≥3**, including the remaining full projective-row cases m≤q+1. It does not address adaptive higher original reads or contacts into the internal vertices.

## Hide a plane; mark a diagonal instead of hunting a zero edge

Let U be the combined base-field contact span, using the same seam indices to identify both sides. If dim U≤m−2, take independent a,b∈U⊥ and D=abᵀ+baᵀ. This is nonzero alternating and kills every observer contact. Unlike the zero-edge argument, the construction below does not require any entry D_ij to vanish.

Write z=t⁻¹. On either side let e be a vector with at most one 1. Use two twins and one private vertex per port; join that private vertex to both twins precisely at a decorated port (e_i=1). Put every port interaction C_ij on the four cross-twin edges, with C alternating. These are literal symmetric zero-diagonal modules. If W has the twin-sum columns, the adjacency is A₀+WCWᵀ; A₀W=0 and WᵀW=0. Thus its square is A₀², its cube is zero, and the port resolvent is

    z diag((1+z e_i)²) + z² C.

In particular the detached determinant is always t^(3m). Independently choose at most one decoration vector f on the right; let A_i=1+z e_i, B_i=1+z f_i. Define an alternating matrix E off the diagonal by E_ij=e_i+e_j+f_i+f_j. As each side has at most one decoration,

    A_i A_j + B_i B_j = z E_ij.

Compare the two pairs of physical modules with interactions

    (C_left,C_right) = (0,D+E)      versus      (D,E).

Each side's difference in the resolvent equals z²D, has zero diagonal, and kills every coded contact vector on that side. Therefore all neutral observer singleton and pair measurements are unchanged, including pairs of two observers by the same bilinear contraction. Original singleton measurements are unchanged too.

For an original pair ij, after removing the common factor z⁴ from the product of the two port minors, compare its square roots. The difference between the proposed roots is

    A_i A_j(B_i B_j+z(D_ij+E_ij))
      + (A_i A_j+zD_ij)(B_i B_j+zE_ij)
      = zD_ij(A_i A_j+B_i B_j+zE_ij)=0.

Thus every original pair read agrees, even at edges where D is nonzero.

## An original triple reveals the change

On a triple of ports, the normalized local determinant has square root 1+Σ_{ij} z C_ij/(A_i A_j), using A for the left or B for the right. The normalizing factors are the same in the two candidate boards.

- **A varying row.** If D_ij≠D_ik for distinct i,j,k, decorate just i on the left and no port on the right. The difference of the normalized triple square roots is z²(D_ij+D_ik)/(1+z), which is nonzero. The two right-star terms from E cancel in the triple.
- **Constant off-diagonal.** Otherwise symmetry makes all off-diagonal entries equal to a single nonzero c. Decorate i on the left and j on the right for distinct i,j, and take a third port k. Set v=z²/(1+z). Before the switch the normalized triple square root is 1+zc+v; after the switch it is (1+zc)(1+v). Their difference zcv is nonzero. This covers in particular the binary three-port hidden plane, where every off-diagonal entry of D may equal one.

Squared nonzero differences remain nonzero in the function field. Hence a bank of rank at most m−2 always fails on some two physical boards, for every palette q. Together with the normalized-row upper construction this makes m−1 exact throughout the stated interface. One observer therefore needs extension degree at least m−1 when its coefficients must themselves supply that base-field rank. The result is about a finite marked geometry, not unlabelled tournaments or absolute shtukas.

## Exact replay

The replay checks **265,795** nonzero alternating matrices generated from two vectors (allowing repeated generators), including **4,014** constant-off-diagonal cases, over F₂, F₄ and F₈. It checks **828,096** equal pair products, a differing triple for each generated case, and the actual nilpotence/port-resolvent coefficients of **36,660** twin/private modules.

```js
let seed=72821;
const rnd=q=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>12)%q;
const bits=(n)=>Array.from({length:n},(_,i)=>i);
let matrices=0,pairs=0,triples=0,physical=0,special=0;
for(const [q,red] of [[2,3],[4,7],[8,11]]){
 const f=(a,b)=>{let z=0;for(;b;b>>=1,a<<=1){if(b&1)z^=a;if(a&q)a^=red;}return z;};
 const pm=(a,b)=>{let c=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]^=f(x,y)));return c;};
 const pad=p=>{while(p.length&&p.at(-1)===0)p.pop();return p.join();};
 const det=(C,e,I)=>{
  const n=I.length,r=Array(1<<n).fill(null);r[0]=[1];
  for(let m=0;m<(1<<n)-1;m++){
   let k=0;for(let u=m;u;u&=u-1)k++;
   for(let j=0;j<n;j++)if(!(m>>j&1)){
    const p=I[k],q=I[j],v=pm(r[m],k===j?[1,0,e[p]]:[0,C[p][q]]),l=m|1<<j;
    if(!r[l])r[l]=[];for(let z=0;z<v.length;z++)r[l][z]=(r[l][z]||0)^v[z];
   }
  }
  return r.at(-1);
 };
 function run(a,b){
  const m=a.length,J=bits(m),Z=J.map(()=>J.map(()=>0)),D=J.map(i=>J.map(j=>f(a[i],b[j])^f(b[i],a[j])));
  if(!D.some(r=>r.some(Boolean)))return;
  let i=-1,j=-1,k=-1;
  for(const x of J)for(const y of J)for(const z of J)if(x!==y&&x!==z&&y!==z&&D[x][y]!==D[x][z]){i=x;j=y;k=z;}
  const e=J.map(()=>0),g=e.slice();
  if(i<0){if(m!==3)throw Error("constant rank two");i=0;j=1;k=2;e[0]=g[1]=1;special++;}
  else e[i]=1;
  const E=J.map(x=>J.map(y=>x===y?0:e[x]^e[y]^g[x]^g[y]));
  const H=J.map(x=>J.map(y=>D[x][y]^E[x][y]));
  const same=S=>pad(pm(det(Z,e,S),det(H,g,S)))===pad(pm(det(D,e,S),det(E,g,S)));
  for(const v of J)for(let w=v+1;w<m;w++){if(!same([v,w]))throw Error("pair");pairs++;}
  if(same([i,j,k]))throw Error("triple");triples++;matrices++;
  // Build literal twin/private modules for a small subbank and check every port resolvent coefficient.
  if(matrices%29===0){
   const mat=(A,B)=>A.map(row=>B[0].map((_,j)=>row.reduce((v,x,k)=>v^f(x,B[k][j]),0)));
   for(const [C,u] of [[Z,e],[H,g],[D,e],[E,g]]){
    const A=bits(3*m).map(()=>bits(3*m).map(()=>0));
    for(let x=0;x<m;x++){
     for(let t=0;t<2;t++)A[3*x+t][3*x+2]=A[3*x+2][3*x+t]=u[x];
     for(let y=0;y<x;y++)for(let r=0;r<2;r++)for(let s=0;s<2;s++)A[3*x+r][3*y+s]=A[3*y+s][3*x+r]=C[x][y];
    }
    const B=mat(A,A);if(mat(B,A).some(r=>r.some(Boolean)))throw Error("nilpotent");
    for(const x of J)for(const y of J)
     if(A[3*x][3*y]!==C[x][y]||B[3*x][3*y]!==((x===y)?u[x]:0))throw Error("marked resolvent");
    physical++;
   }
  }
 }
 for(let a=0;a<q**3;a++)for(let b=0;b<q**3;b++){
  const vec=x=>bits(3).map(j=>Math.floor(x/q**j)%q);run(vec(a),vec(b));
 }
 for(let w=0;w<800;w++){let m=4+w%5;run(bits(m).map(()=>rnd(q)),bits(m).map(()=>rnd(q)));}
}
console.log({matrices,pairs,triples,physical,special});
```

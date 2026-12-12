# Dihedral symmetry cuts the ternary two-defect search to 42 boards

[Cauchy's 218-red exclusion](cauchy_erdos151_connected_ternary_218_exclusion_plane_gluing_20261212.md) used 356 translation classes of doubled pure lines. The full affine action of the linear step symmetries cuts the same census to **42** line classes. If the unique blue edge is marked on each doubled line, Hardy's translation/inversion normalization gives 2,580 placements; under the full affine action this becomes **208**. For three doubled pure lines (the 219-red budget) there are **1,460** placements under the same full affine action. These are orbit counts, not by themselves feasibility tests.

## The exact group

The eight opposite directions have labels 1,3,4,9,10,27,30,37 as in the connected ternary graph. Each direction occurs in one or two mixed relation triples. The four occurring twice are, in cyclic order,

    v₀=1, v₁=3, v₂=27, v₃=10.

They form a basis. Extend v_(i+4)=−v_i. The other four directions are exactly the opposite pairs of v_i+v_(i+1), i=0,1,2,3. Any linear step automorphism preserves the shared/private distinction and the cyclic adjacency of the four shared directions; hence its permutation of them lies in the dihedral group of the square. Over any such permutation there are at most two lifts: each adjacent private direction prescribes the relative signs of its adjacent basis images, so the only remaining sign choice is simultaneous negation.

Both generators lift directly. Rotation is r(v_i)=v_(i+1), reflection s(v_i)=v_(−i). The signed cycle shows r⁴=−I, r⁸=s²=I, and srs=r⁻¹. Thus the linear group is dihedral of order 16 and the translation-extended group has order 81·16=1,296. No claim about possibly nonlinear graph automorphisms is needed.

## Burnside census

There are 216 pure lines. If an affine map has c₁, c₂, c₃ cycles of lengths 1,2,3 on those lines, it fixes C(c₁,2)+c₂ unordered pairs and C(c₁,3)+c₁c₂+c₃ unordered triples. Average these polynomials over the 1,296 maps. The replay enumerates the linear maps independently by images of the standard basis, computes these cycle multiplicities, and counts the 208 marked pair classes as a second check. Under inversion a positive start x shifts to −x−s in the original direction s, so when a direction is reversed in normalization the endpoint adjustment matters. In the marked case the orbit sizes in Hardy's normalized list are 2,4,8,16, with 2,16,66,124 orbits respectively.

An independent run of the exact plane gluing, once per full affine line orbit, rejected all 42 two-defect cases in 9,477 branching nodes. This confirms the already established 219 lower bound without improving it.

## Number bearings

The old [permutohedron ledger](permutohedron_deep_s20bf.out) contains both **42**, the fifth Catalan number, and **1,296**, the number of labeled trees on six vertices. They are independent readings; neither is an explanation of this affine symmetry. The more specific coincidence **2,580** occurs as the number of nonzero order-six Walsh coefficients of Ω₅ in the [early six-vertex tournament profile](walsh_omega_fast.out). There coefficient support is marked by edge-variable subsets, here two physically marked blue edges. The reusable method is to keep those marks until after deciding whether a symmetry moves them.

## Marked Burnside: count placements without enumerating marker assignments

There is a direct transfer from the archive's [signed cycle-index method](../hypotheses/HYP-3540-metagraph-level-multiplicity-sequence.md). For an affine symmetry g and a cycle C of its permutation of the pure lines, let ℓ be the cycle length and w(C) the number of edges in one line of C fixed by the return g^ℓ. This number is independent of which line is used. A g-fixed line selection must include either all or none of C. Without marks it has factor (1+t^ℓ). With one blue edge marked on each selected line the factor is (1+w(C)t^ℓ): a choice of starting mark propagates uniquely around C and is consistent exactly when it returns. Averaging the products over the group gives the two counts coefficient by coefficient. This is a literal cycle-index transfer with a local return weight, not a comparison of just the total sizes.

| Number of doubled pure lines | Unmarked placement orbits | One blue edge marked per line |
|---:|---:|---:|
| 1 | 2 | 2 |
| 2 | 42 | 208 |
| 3 | 1,460 | 35,026 |
| 4 | 69,523 | 5,521,297 |

The table prices symmetry-reduced input size, not feasible palettes. In particular unpacking the blue choices before enforcing consistency would make the next budget test much larger.

## Replay

```js
const R=n=>Array.from({length:n},(_,i)=>i),P=[1,3,9,27],V=R(81).map(x=>P.map(p=>Math.floor(x/p)%3)),mod=x=>(x%3+3)%3,id=v=>v.reduce((s,x,i)=>s+mod(x)*P[i],0),add=V.map(x=>V.map(y=>id(x.map((v,i)=>v+y[i])))),neg=V.map(x=>id(x.map(v=>-v))),S=[1,3,4,9,10,27,30,37];
const trip=[];for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++)if([S[a],neg[S[a]]].some(x=>[S[b],neg[S[b]]].some(y=>[S[c],neg[S[c]]].includes(add[x][y]))))trip.push([a,b,c]);

const stepSet=new Set(S.flatMap(x=>[x,neg[x]])), autom=[];
function cols(A=[]){
 if(A.length===4){
  const f=V.map(x=>x.reduce((s,v,j)=>add[s][[0,A[j],neg[A[j]]][v]],0));
  if(new Set(f).size===81&&S.every(s=>stepSet.has(f[s])))autom.push(f);
  return;
 }
 for(const x of stepSet)if(!A.includes(x)&&!A.includes(neg[x]))cols([...A,x]);
}
cols();
const pure=(i,x)=>Math.min(x,add[x][S[i]],add[x][neg[S[i]]]);
const type=x=>S.includes(x)?S.indexOf(x):S.indexOf(neg[x]);

const lines=[...new Set(S.flatMap((s,i)=>R(81).map(x=>81*i+pure(i,x))))].sort((a,b)=>a-b), idL=new Map(lines.map((x,i)=>[x,i]));

const W=[0n,0n,0n,0n,0n],U=W.slice();
for(const f of autom)for(let h=0;h<81;h++){
 const E=R(648).map(e=>{const i=e/81|0,x=e%81,j=type(f[S[i]]),reversed=f[S[i]]!==S[j];return j*81+add[h][add[f[x]][reversed?f[S[i]]:0]];});
 const J=lines.map(e=>{const i=e/81|0,x=e%81,v=E[e],j=v/81|0,y=v%81;return idL.get(j*81+pure(j,y));});
 const seen=new Uint8Array(216), a=[1n,0n,0n,0n,0n],b=a.slice();
 for(let j=0;j<216;j++)if(!seen[j]){
  let l=0,x=j;do{seen[x]=1;x=J[x];l++;}while(x!==j);
  if(l>4)continue;
  const e=lines[j],i=e/81|0,v=e%81,starts=[v,add[v][S[i]],add[v][neg[S[i]]]];
  let w=0n;for(const p of starts){const s=i*81+p;let t=s;for(let k=0;k<l;k++)t=E[t];if(t===s)w++;}
  for(let k=4;k>=l;k--){a[k]+=a[k-l];b[k]+=w*b[k-l];}
 }
 for(let j=0;j<=4;j++){U[j]+=a[j];W[j]+=b[j];}
}
if(U[2]!==42n*1296n||U[3]!==1460n*1296n||W[2]!==208n*1296n)throw Error("census");
console.log({unmarked:U.map(x=>String(x/1296n)),marked:W.map(x=>String(x/1296n))});

```

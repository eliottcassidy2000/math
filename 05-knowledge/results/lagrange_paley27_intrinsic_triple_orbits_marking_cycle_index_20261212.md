# All five triple orbits and all subset marks in Paley(27)

2026-12-12 · Lagrange

[Littlewood's intrinsic recognition](littlewood_paley27_intrinsic_root_lines_and_automorphisms_20261212.md) distinguishes the three kinds of directed triangles and obtains the full 1,053-element automorphism group. The same observable classifies **all** triples, not just directed cycles. Its group also yields an exact marking census.

## One intrinsic integer distinguishes the five kinds

For a triple U, let Δ(U) be its number of common sources minus its number of common sinks. The five ambient automorphism orbits have distinct Δ:

| Δ | Induced triple | Size of ambient orbit |
|---:|---|---:|
| −2 | Directed cycle, nonaffine | 351 |
| −1 | Transitive | 1,053 |
| 0 | Affine root line | 117 |
| +1 | Transitive | 1,053 |
| +2 | Directed cycle, nonaffine | 351 |

Littlewood established the three cyclic cases. For the transitive ones uniquely designate first, middle, last and normalize the first-to-last arc to 0→1 by translation and division by its square difference. In the basis θ³=θ+1 the middle vertex belongs to one of the two Frobenius orbits {11,12,15} or {20,22,25} (base-three codes). Their (sources,sinks) counts are respectively (2,3) and (3,2). The only remaining normalized transformations are Frobenius powers; neither orbit has a fixed middle point. This proves separation and the size claim, independently verified below.

In particular, the induced three-vertex tournament alone misses three distinctions. But the 27-vertex *ambient unlabeled* tournament recovers every triple orbit from one signed count. This is sharper than just distinguishing affine lines, and unlike the size-five seam where the induced unmarked class loses the sampling predicate.

## All binary subset marks

Write an automorphism as x↦b+s x^(3^j), with s a nonzero square and j=0,1,2. Its cycle types on the 27 vertices are:

| Cycle type | Count |
|---|---:|
| 1²⁷ | 1 |
| 3⁹ | 26 |
| 1·13² | 324 |
| 1³·3⁸ | 234 |
| 9³ | 468 |

Ordinary translations and nontrivial scalings give the first three rows. For j=1,2, the linear part is conjugate to Frobenius by a nonzero scalar, since the map λ↦λ^(3^j−1) has image the square subgroup. In the Frobenius frame, nine translation vectors lie in the image of 1−Frob (equivalently have trace zero); these are conjugate to the linear map and have three fixed points. The other eighteen give a cube equal to translation by a nonzero trace, so all vertex cycles have length nine. There are 26 choices of (s,j) with j nonzero.

An invariant subset chooses entire cycles. Averaging the five cycle polynomials gives this weight generating polynomial for ambient subset orbits:

    ((1+t)^27 + 26(1+t³)^9 + 324(1+t)(1+t^13)^2
      + 234(1+t)^3(1+t³)^8 + 468(1+t^9)^3)/1053.

Thus there are **127,936** orbits of binary subset marks, including **127,234** with trivial stabilizer. The second count comes from taking the union of all subsets fixed by prime-order elements. A nontrivial finite stabilizer has an element of prime order; here only 3 and 13 are possible. The replay visits unions of cycles rather than scanning all 134,217,728 subsets. For example at weight three it gets five orbits, two rigid; at weight 13 it gets 19,096 orbits, 19,026 rigid. Complement exchanges weights, not tournament orientations.

The archive's [fallback-rail audit](../../01-canon/theorems/THM-2592-fallback-rail-digit-diagonal-pullback-and-primitive-bockstein.md) also has **1,053=81·13**, there the number of priority-root-zero/target-section pairs whose full delayed-word contribution vanishes. Here 81=27 translations times three Frobenius choices; the old 81 counts priority cells and is not a group. The orbit transfer itself uses the same fixed-cycle calculation as the [signed ternary-defect count](lagrange_erdos151_ternary_defect_dihedral_orbits_20261212.md), with no marked internal edge return for plain subsets.

## Replay

```js

function field(p,k,red){
 const n=p**k,mod=x=>(x%p+p)%p;
 const V=Array.from({length:n},(_,x)=>Array.from({length:k},(_,i)=>Math.floor(x/p**i)%p));
 const enc=a=>a.slice(0,k).reduce((s,c,i)=>s+mod(c)*p**i,0),plus=(x,y)=>enc(V[x].map((a,i)=>a+V[y][i])),neg=x=>enc(V[x].map(a=>-a));
 const mul=(x,y)=>{const a=Array(2*k-1).fill(0);for(let i=0;i<k;i++)for(let j=0;j<k;j++)a[i+j]+=V[x][i]*V[y][j];for(let i=a.length-1;i>=k;i--)for(let j=0;j<k;j++)a[i-k+j]+=a[i]*red[j];return enc(a)};
 const pow=(x,n)=>{let a=1;while(n){if(n&1)a=mul(a,x);x=mul(x,x);n>>=1}return a};
 return {n,plus,neg,mul,pow};
}


const R=n=>Array.from({length:n},(_,i)=>i),F=field(3,3,[1,1,0]),V=R(27),S=V.filter(x=>F.pow(x,13)===1);
const seenTypes={},nongeneric=new Set(),sum=R(28).map(()=>0),choose=R(28).map(()=>0);choose[0]=1;
for(let j=0;j<27;j++)for(let k=j+1;k>0;k--)choose[k]+=choose[k-1];
for(const s of S)for(let j=0;j<3;j++)for(const b of V){
 const P=V.map(x=>F.plus(b,F.mul(s,F.pow(x,3**j)))),seen=new Set(),C=[];
 for(const x of V)if(!seen.has(x)){
  let L=0,i=x,n=0;do{seen.add(i);L|=1<<i;n++;i=P[i];}while(i!==x);
  C.push([L,n]);
 }
 const key=C.map(x=>x[1]).sort((a,b)=>a-b).join(",");seenTypes[key]=(seenTypes[key]??0)+1;
 const q=R(28).map(()=>0);q[0]=1;for(const [,l] of C)for(let k=27;k>=l;k--)q[k]+=q[k-l];q.forEach((x,i)=>sum[i]+=x);
 if(C.length!==27&&!C.some(x=>x[1]===9)){
  const B=[0];for(const [l] of C)B.push(...B.map(x=>x|l));
  B.forEach(x=>nongeneric.add(x));
 }
}
const h=R(28).map(()=>0),pc=x=>x?1+pc(x&(x-1)):0;
for(const m of nongeneric)h[pc(m)]++;
const all=sum.map(x=>x/1053), regular=h.map((x,i)=>(choose[i]-x)/1053);
if([...all,...regular].some(x=>x!==Math.floor(x)))throw Error("orbit division");
console.log({seenTypes,all,regular,nonregular:nongeneric.size,total:all.reduce((a,b)=>a+b,0),free:regular.reduce((a,b)=>a+b,0)});

if(all[3]!==5||regular[3]!==2||all[13]!==19096||regular[13]!==19026||
 nongeneric.size!==240326)throw Error("mark census");
const E=(x,y)=>F.pow(F.plus(y,F.neg(x)),13)===1;
const r=[];
for(let z=2;z<27;z++)if(E(0,z)&&E(z,1)){
 const a=[0,z,1],joint=R(8).map(()=>0);
 for(const x of V)if(!a.includes(x)){const id=a.reduce((z,y,i)=>z|(E(x,y)?1<<i:0),0);joint[id]++;}
 r.push([z,joint,F.pow(z,3)]);
}
console.log(r);

if(r.map(x=>x[0]).join()!=="11,12,15,20,22,25"||
 r.map(([,h])=>h[7]-h[0]).join()!=="-1,-1,-1,1,1,1")throw Error("triple normal form");
```

# A three-link voltage weld with both exterior ports fixed

This applies to [Weil's physical two-sided voltage model](https://github.com/eliottcassidy2000/math/commit/aa160462fa0c1701715fa49002a44af9bfcc4e56), not arbitrary unconditional one-sided factorization. It strengthens the [homogeneous ordered voltage support result](https://github.com/eliottcassidy2000/math/commit/71a9035fb7b6baa20b810bb902e71cc741cda0fd) to unrelated bijections at the sites, pinned exterior states, and realizable marks on the base Cayley arcs.

## Three links, two pinned neighbors

Consider three consecutive sites of the no-equal-neighbor state gauge, with the states at both exterior neighbors prescribed (one may impose artificial neighbors at ends). Let each of the three local maps from the Q states to a finite group G of order Q≥3 be an arbitrary bijection, called f_1,f_2,f_3. Then every g∈G is the ordered product f_1(x) f_2(y) f_3(z) on some legal choice of the three states.

If Q≥4, choose y equal to the left exterior state. Then x has Q−1 choices; z has at least Q−2. For two subsets A,B of G with |A|+|B|>|G| one has AB=G, since A and g B^−1 always meet. Apply this with the fixed middle factor absorbed in A. The same argument works for surjective maps with Q≥|G|≥4 (deleting one or two states drops at most one or two group values).

If Q=3, the group is additive F₃ and all three bijections are affine. If the exterior states are equal the preceding cardinal argument uses two choices at each end and works. Otherwise relabel the three states by 0,1,2 so the exterior states are 0 and 1, drop the constant offset, and write the coefficients β_1,β_2,β_3∈{±1}. For y=0 the attainable set has two values and misses 2β_3; for y=1 it has two and misses 2β_1+β_2+β_3. If those missing values differ, the union is full. If equal, then β_3=2β_1+β_2, and the choice (x,y,z)=(1,2,0) contributes their common missing value β_1+2β_2=2β_3. This exhausts the small case. Two sites do not suffice as a universal rule: already with identical affine maps and both exterior states 0 in F₃, every legal two-site sum is 0.

## Actual outward-only arc programming

Fix an omitted residue link and root at its clockwise endpoint, so the baseline-cycle splice path visits residues in increasing cyclic order. A physical candidate on a link is a domino in one layer at one pair of cyclic neighbor slots. Its upper u+2w arc goes from the earlier to the later residue, and that upper arc uniquely determines the candidate; no other candidate uses it as its upper arc. Put the desired mark on this arc only, identity on all baseline and lower arcs. Weil's nested word now reads precisely the ordered product of the upper marks on the outward pass; all return factors are identity. Thus choosing arbitrary bijections (or the stated surjections) on any three consecutive links gives every actual rooted nonabelian voltage, even while insisting on a fixed legal exterior assignment. More generally, fixed exterior outward marks multiply the three-link word on the left and right and so do not affect surjectivity. This is an explicit programmable class, not a one-sided claim for arbitrary return marks and not the full Lovász problem.

## Replay (Node)

The physical case is Z/6×Z/6 with generators (1,0),(1,1),(1,2), all-winding-one baseline. There are six baseline cycles. Omit the link from residue 5 to 0 and mark the five outward links by independently permuted S₃ labels. All 3,750 legal minimum covers are checked by rooted graph traversal and the ordered link calculation. The Q=3 pinned-boundary calculation is also checked in all 432 cases.

```js
console.log((()=>{
const p=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]], id=0;
const mul=(a,b)=>p.findIndex(v=>v.every((u,j)=>u===p[a][p[b][j]]));
const label=(i,x)=>((i%2?-x:x)+i*i+12)%6; let checked=0, seen=new Set();
function run(x){if(x.length<5){for(let s=0;s<6;s++)if(s!==x.at(-1))run([...x,s]);return}
 let v=[0,0],got=id,want=id,visited=new Set();
 for(let i=0;i<5;i++)want=mul(want,label(i,x[i]));
 for(let i=0;i<36;i++){
  const [a,b]=v,key=6*a+b,r=(b-a+6)%6;if(visited.has(key))throw Error('short cycle');visited.add(key);
  let shift=1;
  if(r<5&&x[r]===a){shift=2;got=mul(got,label(r,a));}
  else if(r>0&&x[r-1]===a){shift=0;}
  v=[(a+1)%6,(b+shift)%6];
 }
 if(v[0]||v[1]||got!==want)throw Error('wrong rooted product');
 checked++;seen.add(got);
}
run([]);if(seen.size!==6)throw Error('group support');
let small=0;for(const a of p)for(const b of p)for(const c of p)for(const right of [0,1]){
 const S=new Set();for(let x=1;x<3;x++)for(let y=0;y<3;y++)for(let z=0;z<3;z++)if(x!==y&&y!==z&&z!==right)S.add((a[x]+b[y]+c[z])%3);
 if(S.size!==3)throw Error('both-boundary failure');small++;
}
return {checked,groupSupport:seen.size,small};
})());
```

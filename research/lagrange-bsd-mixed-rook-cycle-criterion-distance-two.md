# Mixed triangle banks: the rook cycle criterion and a sharp 3-by-3 case

The [Harary repair bank](https://github.com/eliottcassidy2000/math/blob/b770a7219a3eb749e12faa80d8653c9bdd640a8f/research/bsd-quaternion-intermediate-mixed-bank-harary.md) repairs cross edges using anchored cut codes, and [Euler's general incidence lower bound](https://github.com/eliottcassidy2000/math/blob/f1990a958bc50e6d7fdc976036c6569f93db3e63/research/euler-bsd-quaternion-distance-k-minimum-mixed-bank.md) prices the two shores. There is an exact test for an arbitrary bank: both the connectivity and a specific cycle-space image matter. This gives an intermediate sharp minimum: for three roots and three leaves, distance two costs **exactly 12** distinct mixed triangles. The anchored cut construction costs 14 in this case.

## Criterion

Make the cross edges into vertices of a rook graph J: vertex (r,i) is the edge from root r to leaf i. Each measurement makes one edge of J. A triangle with one root joins two vertices in its root row and is colored by the pair of leaves; a triangle with one leaf similarly joins two vertices in its leaf column and is colored by the pair of roots. The color of a graph edge is precisely the remaining same-shore edge in the triangle.

Over F₂, summing colors around a graph cycle of J gives one cycle vector on each complete shore graph. This holds because projecting a closed walk onto either shore produces a closed walk after dropping stationary moves. This defines a linear map

    π : Z₁(J) → Z₁(K_roots) ⊕ Z₁(K_leaves).

Write c for the number of components of J, counting isolated vertices, and h=binom(k−1,2)+binom(m−1,2). The number of invisible binary dimensions **modulo switching** is exactly

    (c−1) + h − rank π.

In particular, a bank has distance at least d if and only if after deleting **any** d−1 measured triangles, J is connected and π surjects.

**Proof.** Write the binary sign difference on a cross edge as u_(r,i) and those on same-shore edges as s. A measurement on a rook edge xy with color e is u_x+u_y+s_e. Modulo the switches within each shore, s is a functional on the direct sum of its two cycle spaces. For all measurements to vanish, x↦u_x is a potential with prescribed edge differences s_color. It exists iff every cycle sum is zero, that is, iff the functional annihilates the image of π. When it exists, it has one free constant per component. Switching the whole of one shore changes all those constants simultaneously and does not change s. This gives exactly the dimension above. Deleting any d−1 measurements is precisely the criterion that no nonzero switching difference is supported on fewer than d coordinates. The test can also be applied at each smaller deletion count if a particular bank has fewer than d−1 rows.

## Sharp 3-by-3 and a hostile bank

Label roots 0,1,2 and leaves 3,4,5. The bank

    013 014 023 024 034 035 045 123 125 134 135 245

has rank ten after any one deletion and hence distance two. The incidence lower bound is already 12, since there are six same-shore edges each requiring two observations. Every triangle pays for exactly one such edge.

Coverage and connectivity **alone** would give a wrong answer. For

    013 014 023 025 034 035 124 125 134 145 235 245

all six colors occur twice and the rook graph remains connected after any single deletion. Yet flipping the four edges 12,15,24,45 gives the all-zero measured difference. In the star-at-0 gauge this difference is visibly nonzero. It leaves one hidden same-shore cycle direction.

The replay checks all 729 banks paying exactly twice per color. Exactly 144 have a rook graph that survives every one-edge deletion. Of these 138 have full switching distance two, and six fail even without deletions. This is a finite model of why a joint gluing or rank condition is separate from local redundancy, not a BSD arithmetic proof. The same assigned labels can be inherited from the [trimmed quaternionic volume model](https://github.com/eliottcassidy2000/math/blob/1f1e967d34bc9cda4c13385306d003fadeb3186e/research/bsd-quaternion-multiroot-trimmed-bank-optimal-gap.md); discarding unused triangle queries does not reduce its per-measurement magnitude bound.

```js
const got=(()=>{
const n=6,k=3,m=3;
const F={};let e=0;
for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)F[i+","+j]=1<<(e++);
const T=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let l=j+1;l<n;l++){
 if(i>=k||l<k)continue;const v=(F[i+","+j]||0)^(F[i+","+l]||0)^(F[j+","+l]||0);
 const key=j<k?i+","+j:j+","+l;
 const x=i*m+(j<k?l:j)-k, y=(j<k?j:i)*m+l-k;
 T.push({tri:[i,j,l],v,key,x,y});
}
const keys=[...new Set(T.map(x=>x.key))], H=new Array(6).fill(0);
const rank=rows=>{const a=new Uint16Array(e);let r=0;for(let x of rows)for(;x;){const h=31-Math.clz32(x);if(a[h])x^=a[h];else{a[h]=x;r++;break;}}return r;};
function connect(S,skip){const seen=new Set([0]);for(let size=-1;size!==seen.size;){size=seen.size;for(const f of S)if(f!==skip){if(seen.has(f.x))seen.add(f.y);if(seen.has(f.y))seen.add(f.x);}}return seen.size===9;}
let count=0,legal=0,good=null,bad=null,ratio={};
function go(j,S){
 if(S.length===12){
  if(H.some(x=>x!==2))return;count++;
  if(!connect(S,null)||S.some(x=>!connect(S,x)))return;legal++;
  const r=rank(S.map(x=>x.v)),d=r<e?0:S.some(f=>rank(S.filter(x=>x!==f).map(x=>x.v))<e)?1:2;
  ratio[d]=(ratio[d]??0)+1;
  if(d===2&&!good)good=S.map(x=>x.tri.join(""));
  if(d<2&&!bad)bad={d,rank:r,S:S.map(x=>x.tri.join(""))};
  return;
 }
 for(let h=j;h<T.length&&T.length-h>=12-S.length;h++){
  const f=T[h],p=keys.indexOf(f.key);if(H[p]===2)continue;
  H[p]++;go(h+1,[...S,f]);H[p]--;
 }
}
go(0,[]);
return {count,legal,ratio,good,bad};
})();
if(JSON.stringify(got)!=="{\"count\":729,\"legal\":144,\"ratio\":{\"0\":6,\"2\":138},\"good\":[\"013\",\"014\",\"023\",\"024\",\"034\",\"035\",\"045\",\"123\",\"125\",\"134\",\"135\",\"245\"],\"bad\":{\"d\":0,\"rank\":9,\"S\":[\"013\",\"014\",\"023\",\"025\",\"034\",\"035\",\"124\",\"125\",\"134\",\"145\",\"235\",\"245\"]}}")throw Error("3-by-3 census");
```

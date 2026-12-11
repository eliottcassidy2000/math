# A face-incidence budget for scattered Rule 30 rotation repairs

December 11, 2026. The consecutive-column repair bounds do not directly constrain scattered vertex edits. Here is a separate obstruction **for repairs of the particular one-column twelve-tick rotation** obtained by lifting [Hardy's four-tick winding seam](https://github.com/eliottcassidy2000/math/blob/d1872fb4d8f6e747120b0e04d4c9edbfbbd3f170/05-knowledge/results/hardy_rule30_four_tick_winding_and_twelve_tick_patch_barrier_20261211.md). At every odd spatial width w≥5, lowering its genus from 3w+3 requires changing the cyclic rotations at **at least five vertices**, even if the edits are scattered. This does not bound the unrestricted genus or the number of changed columns.

## General face-incidence lemma

Start from an orientable rotation of a graph with simple face boundaries. Let S be the set of vertices whose rotations change. If F and F' are the old and new face counts, then

    F'−F ≤ floor((Σ_f max(0, |∂f∩S|−2))/2),

where f runs over the old faces. In particular any one- or two-vertex edit cannot improve the genus.

Indeed cut the old face circuits at edited vertices. Unaffected circuits stay. A face meeting S once produces one path segment whose endpoints coincide. A face meeting it r≥2 times produces r segments, each between distinct vertices, by the simple-boundary hypothesis. Reconnecting the segments according to the new rotations produces new circuits. Those using only coincident-end segments consume at least one such segment; all other circuits consume at least two between-vertex segments to close. Thus on the changed part the new face count is at most the number of old one-hit faces plus floor(total segments from multi-hit faces/2). Subtract the old one-hit and multi-hit counts to get the bound. For fixed vertex and edge counts, any genus decrease must increase the face count by at least two.

## Application to the lifted twelve-tick seam

The two winding squares lift to simple length-12 faces; the others remain simple squares. From the local rotation one gets:

* No triple of vertices lies in two distinct old faces.
* For every four-vertex set S, the incidence budget Σ_f max(0,|∂f∩S|−2) is at most 3.

The second statement can be checked by counting the four triples contained in S and subtracting twice the number of old faces that contain all of S. The replay checks the two statements at widths 5,7,9,17: the largest triple multiplicity is 1 and the largest four-set budget 3 in each.

Here is why the finite checks suffice for arbitrary widths. In the cylinder, every old face lies in an interval of spatial columns of span at most two: for a square its at most four unit steps return in space; the two long faces repeat the four-tick seam word with zero spatial voltage. If a triple occurs twice, all its vertices are pairwise within cyclic distance two. If a four-set budget were at least four after triple uniqueness, all four of its triples would need to occur (and no face could contain the four-set), so again all pairs would be within cyclic distance two. For w≥7 any such set lies in one spatial interval of span two: lift relative to one member into [−2,2]; if the two extremes have difference three or four, their circular distance is still at least three. Every face meeting that interval and counted by these tests stays within its two-column enlargement. For w≥9 this enlargement is a true interval of at most seven columns, sees at most one seam column, and its possible rotation patterns all occur at width 17: windows meeting the seam are determined by the offset from it (with parity fixed by odd w); windows missing it occur in both ordinary checkerboard phases. The traced long face type near the seam is also identical, since it repeats precisely the same four-tick word. Hence no new incidence violation can appear at larger odd widths. Widths 5 and 7 were checked separately.

The lemma now gives F'−F≤1 for up to four changes (and it is even), proving the stated obstruction.

## Replay

```js
const r=(()=>{
const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]],P=[[2,5,4,0,1,3],[3,4,0,5,2,1],[1,5,4,0,3,2],[3,0,5,4,2,1]];
const dx=[0,1,-1,0,-1,1],dt=[1,1,1,-1,-1,-1],mod=(j,n)=>(j%n+n)%n;
const comb=(a,k,cb,i=0,p=[])=>{if(!k){cb(p);return;}for(let j=i;j<=a.length-k;j++)comb(a,k-1,cb,j+1,[...p,a[j]]);};
const row=[];
for(const w of [5,7,9,17]){
 const h=12,N=h*w,D=6*N,used=new Uint8Array(D),T=new Map(),Q=new Map(),F=[];
 for(let d=0;d<D;d++)if(!used[d]){let a=d,v=[];
 do{used[a]=1;const k=a/6|0,j=a%6,x=mod(k%w+dx[j],w),y=mod((k/w|0)+dt[j],h);
 v.push(k);const r=x===w-1?P[y%4]:R[(x%2)+2*(y%2)];a=6*(y*w+x)+r[(j+3)%6];
 }while(a!==d);
 if(new Set(v).size!==v.length)throw Error("non-simple");
 v.sort((a,b)=>a-b);F.push(v);
 for(const [j,C] of [[3,T],[4,Q]])comb(v,j,l=>{let q=l.join();C.set(q,(C.get(q)||0)+1);});
 }
 let mx=0,S=null,C4=0; for(const [s] of T)for(let v=0;v<N;v++){
  const a=s.split(",").map(Number);if(a.includes(v))continue;
  a.push(v);a.sort((x,y)=>x-y);let n=-2*(Q.get(a.join())||0);
  comb(a,3,t=>{n+=T.get(t.join())||0;});
  C4++;if(n>mx){mx=n;S=a;}
 }
 row.push({w,maxTriple:Math.max(...T.values()),maxFourExcess:mx,S,C4});
}
return row;
})();
for(const q of r)if(q.maxTriple!==1||q.maxFourExcess!==3)throw Error(JSON.stringify(q));
console.log(r);
```

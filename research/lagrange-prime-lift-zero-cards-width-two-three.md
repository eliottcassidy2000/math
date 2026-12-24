# No invisible integral H3 on the first two nontrivial prime-lift zero cards

In the sparse diagonal-return construction, the [common detector](https://github.com/eliottcassidy2000/each-problem/commit/6645e2191f2681c6efaa206e2fc41d292e332892) vanishes on ten cards at exactly 2t vertex deletions. These delete two adjacent whole blocks on one shore. For t=2 and t=3, **the entire fine-card integral H₃ is zero** on all ten cards, not just the common read.

Rotation of the A labels with the opposite rotation of B labels preserves the fine return rule. It moves any adjacent deletion on a shore to a specified adjacent pair. Exchanging shores and negating coarse indices reverses the coarse orientations; reverse the fine index in every block as well to reverse the transitive internal directions, while preserving the equal-index matching. Thus the ten cards are all isomorphic up to taking the converse. The converse induces a chain isomorphism by reversing words with the sign (-1)^(p(p+1)/2) in degree p.

| t | Vertices | Allowed 3-paths | Allowed 4-paths | rank raw D₃ | rank raw D₄ | rank forbidden projection of D₄ |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 16 | 4198 | 24504 | 2135 | 16928 | 14865 |
| 3 | 24 | 21156 | 179286 | 7792 | 96239 | 82875 |

The formula |A₃|−rank D₃−rank D₄+rank(forbidden D₄) gives zero. The raw D₄ image is saturated by unit pivots (indeed all three reductions finish with only unit pivots). Thus the boundary lattice in cycles is saturated and no integral torsion is hidden. Largest intermediate absolute coefficient: 3 at t=2 and 4 at t=3. This is finite; t≥4 and an all-order vanishing proof remain open.

Archive lenses: [the Paley exception](https://github.com/eliottcassidy2000/math/commit/22f936885a4c1f7275d79326be363e3efbc558c9), [relative acyclicity](https://github.com/eliottcassidy2000/math/commit/de30198be2b3ac17ceece4bfbeb184b717db6753), and [zero inclusion with nonzero Betti numbers](https://github.com/eliottcassidy2000/math/commit/12d9bf2b24295e7ddfcef15a0abcc64c92476de9). The last point is why a certificate of zero detector score is not used as a substitute for the rank and saturation checks.

## Unit-pivot replay

```js
function calc(t){
const V=Array.from({length:10*t},(_,x)=>x).filter(x=>Math.floor(x/t)>1);
const E=(x,y)=>{
 let i=Math.floor(x/t),j=Math.floor(y/t);
 if(i===j)return x<y;
 if((i<5)===(j<5))return [1,2].includes((j-i+5)%5);
 return (i<5)!==((i+j-5)%5===0&&x%t===y%t);
};
const C=Array.from({length:10*t},(_,x)=>V.filter(y=>E(x,y)));
let p=V.map(x=>[x]);
const ord=t*10, enc=p=>p.reduce((a,x)=>a*ord+x,0);
const mk=H=>H.map(w=>w.flatMap((_,i)=>{let q=w.slice();q.splice(i,1);if(q.some((x,j)=>j&&x===q[j-1]))return [];return [[enc(q),i%2?-1:1,q.every((x,j)=>!j||E(q[j-1],x))]];}));
function reduce(cc,bad=false){
const B=[],M=new Map(),wait=[];let max=0;
function ins(v){for(;;){let k=Infinity; for(const i of v.keys()){let j=M.get(i);if(j!==undefined&&j<k)k=j;} if(k===Infinity)break;const [i,col]=B[k],a=v.get(i);for(let [j,b] of col){let c=(v.get(j)||0)-a*b;if(c){if(!Number.isSafeInteger(c))throw Error("overflow");v.set(j,c);max=Math.max(max,Math.abs(c));}else v.delete(j);}}
if(!v.size)return 0;const p=[...v].find(([i,a])=>Math.abs(a)===1);if(!p)return 2;const [i,c]=p;if(c<0)for(let [j,a] of v)v.set(j,-a);M.set(i,B.length);B.push([i,v]);return 1;}
for(let f of cc){let v=new Map();for(let [i,a,ok] of f){if(bad&&ok)continue;let z=(v.get(i)||0)+a;z?v.set(i,z):v.delete(i);}if(ins(v)===2)wait.push(v);}
for(let go=true;go;){go=false;for(let i=wait.length-1;i>=0;i--){let r=ins(wait[i]);if(r!==2){wait.splice(i,1);if(r)go=true;}}}
return [B.length,wait.length,max];
}
for(let i=0;i<3;i++)p=p.flatMap(w=>C[w.at(-1)].map(x=>[...w,x]));let n3=p.length,R=reduce(mk(p));p=p.flatMap(w=>C[w.at(-1)].map(x=>[...w,x]));let n4=p.length,D=mk(p), B=reduce(D),Q=reduce(D,true);return {t,n3,n4,R,B,Q,beta:n3-R[0]-B[0]+Q[0]};
}
for (const t of [2,3]) {
  const r=calc(t);
  if(r.beta||[r.R,r.B,r.Q].some(x=>x[1]))throw Error("not certified");
  console.log(r);
}
```

# The named 31-site reserve has at most 143 progression blocks

The [two-saturated-clock obstruction](https://github.com/eliottcassidy2000/math/blob/d237b5f7a4b094d7f7bd023d6babf57e37e00f63/research/tournament-31-named-reserve-two-saturated-clocks-impossible.md) leaves 146 as the first possible rung. The integer layer charge at modulus 33 and the physical four-cycle test jointly exclude that rung too. Thus **143 is an upper bound** for a Steiner system inside this named reserve; attainment is not proved.

## Scalar test: at 146, one clock must still be saturated

In each oriented doubling clock give the successive five undirected step classes weights 1,−2,4,−8,16 modulo 33. Each progression uses two edges in its layer and one in the next, so weighs zero, including across the wrap (2·16+1=33). All 155 edges in a clock weigh 31·(1−2+4−8+16)=11 mod 33. Thus the mixed blocks in a completed system must independently supply residue 11 in each of the three clocks. This is the [marked integer-lifting checksum](https://github.com/eliottcassidy2000/math/blob/5389b502d8251c92824fd4ed527d09fa8315f18a/research/littlewood-mersenne-marked-pair-syndrome-and-three-faults.md), not just the earlier charge mod 3.

At 146 there are nine mixed triangles. List their multiplicities over the fifteen translation-orbit signatures of the named reserve. Enumerate all nonnegative multisets of size nine; require each of the three residues, and require the three edge counts to be 5+3r_i for nonnegative deficiencies r_i. The only surviving profiles are cyclic rotations of (0,1,3), with 55 multisets each. In particular both cyclic arrangements of the all-deficient case are eliminated.

## Physical test: the missing singleton edges would form a four-cycle

Name the saturated clock X, followed by Y,Z in the fixed mixed-type cycle XXY, YYZ, ZZX. The charge equations with profile (0,1,3) force counts (0,4,5) of these three types. The five ZZX triangles each have one X edge, covering the directed X rainbow cycle, and their two Z edges form a path with the same two endpoints as their X edge. Therefore these ten Z edges have even degree at every site. The full Z clock has even degree, and all progression triangles contribute even degree. It follows that the other four Z edges, one from each YYZ triangle, have even degree at every site. Four distinct simple edges with even degrees form a 4-cycle.

On the named reserve each physical Z edge lies in exactly one mixed triangle with Z as the singleton color, checked below. Its 4-cycle therefore forces the four YYZ triangles. Their eight Y edges must have the Y layer charge 11, because they are the only mixed Y edges. None do. This final test stays on the physical board: an admissible multiset of signatures need not fit together around an actual cycle.

The exact replay below checks both reductions. The per-color four-cycle counts are 775 each; the edge-disjoint forced triangles survive in 744,682,620 cases respectively (indexed by the saturated clock X, Y, or Z in the fixed reference). Zero cases survive the remaining layer charge.

```js
const N=31,P=[[[0,1,3],[0,4,12],[0,5,14],[0,6,16],[0,7,18]],[[0,1,5],[0,2,10],[0,3,14],[0,6,18],[0,7,16]],[[0,1,7],[0,2,11],[0,3,15],[0,4,14],[0,5,13]],[[0,1,9],[0,2,5],[0,4,15],[0,6,19],[0,7,17]],[[0,1,11],[0,2,7],[0,3,19],[0,4,13],[0,6,14]],[[0,1,12],[0,2,6],[0,3,13],[0,5,22],[0,7,15]],[[0,1,13],[0,2,22],[0,3,7],[0,5,15],[0,6,23]],[[0,1,14],[0,2,23],[0,3,9],[0,4,20],[0,5,12]],[[0,1,15],[0,2,9],[0,3,21],[0,4,23],[0,5,11]],[[0,1,17],[0,2,27],[0,3,8],[0,7,20],[0,9,19]],[[0,1,21],[0,2,14],[0,3,27],[0,5,23],[0,6,15]],[[0,1,23],[0,2,15],[0,3,20],[0,4,10],[0,5,24]],[[0,1,25],[0,2,19],[0,3,11],[0,4,22],[0,5,21]],[[0,1,27],[0,2,18],[0,3,25],[0,7,21],[0,8,19]],[[0,1,29],[0,4,17],[0,5,25],[0,7,23],[0,9,21]],[[0,1,18],[0,2,28],[0,4,25],[0,7,22],[0,8,20]],[[0,1,19],[0,2,26],[0,3,23],[0,4,21],[0,6,22]],[[0,1,20],[0,2,24],[0,3,26],[0,4,18],[0,6,21]],[[0,1,4],[0,2,12],[0,5,16],[0,6,13],[0,8,17]],[[0,1,6],[0,2,13],[0,3,10],[0,4,16],[0,8,22]],[[0,1,8],[0,2,21],[0,3,16],[0,4,9],[0,6,17]],[[0,1,10],[0,2,8],[0,3,18],[0,4,11],[0,5,17]],[[0,1,26],[0,2,16],[0,3,12],[0,4,24],[0,8,18]]];
const key=t=>t.slice().sort((a,b)=>a-b).join(",");
const gone=new Set();for(const B of P)for(const T of B)for(let s=0;s<N;s++)gone.add(key(T.map(x=>(x+s)%N)));
const md=x=>(x%N+N)%N, d=x=>Math.min(md(x),md(-x)), lab=[1,3,5];
const D=lab.map(a=>Array.from({length:5},(_,i)=>d(a*2**i)));
const C=(a,b)=>D.findIndex(S=>S.includes(d(a-b)));
const wt=(a,b,c)=>(-2)**D[c].indexOf(d(a-b));
const e=t=>t.map((x,i)=>[x,t[(i+1)%t.length]]);
const ek=(a,b)=>Math.min(a,b)*31+Math.max(a,b);
const eq11=x=>((x%33)+33)%33===11;
const one=D.map(()=>new Map()), V=[];
for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++){
 const t=[a,b,c];if(gone.has(key(t)))continue;
 const E=e(t), cols=E.map(z=>C(...z));
 if(new Set(cols).size===1)continue;
 if(new Set(cols).size!==2)throw Error("three colors");
 const s=cols.find(i=>cols.filter(j=>i===j).length===1);
 const k=ek(...E[cols.indexOf(s)]);if(one[s].has(k))throw Error("ambiguous singleton");
 one[s].set(k,t);
 const R=t.map(z=>t.map(w=>md(w-z)).sort((a,b)=>a-b));
 if(!a&&!R.some(r=>r[1]<b||r[1]===b&&r[2]<c)){
  V.push([D.map((_,i)=>cols.filter(j=>i===j).length),
   D.map((_,i)=>E.filter(z=>C(...z)===i).reduce((s,z)=>s+wt(...z,i),0))]);
 }
}
if(V.length!==15||one.some(A=>A.size!==155))throw Error("bad reserve");
const count={};
function walk(k,j,u,w){
 if(!j){if(!w.every(eq11))return;const r=u.map(x=>(x-5)/3);
  if(r.some(x=>x<0||x%1))return;const k=String(r);count[k]=(count[k]||0)+1;return;}
 if(k===V.length)return;const [A,B]=V[k];
 for(let h=0;h<=j;h++)walk(k+1,j-h,u.map((x,i)=>x+h*A[i]),w.map((x,i)=>x+h*B[i]));
}
walk(0,9,[0,0,0],[0,0,0]);
if(Object.keys(count).length!==3||["0,1,3","1,3,0","3,0,1"].some(k=>count[k]!==55))throw Error("inventory");
for(let x=0;x<3;x++){
 const y=(x+1)%3,z=(x+2)%3;let n=0,clean=0;
 for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++)for(let d=c+1;d<N;d++)
 for(const p of [[a,b,c,d],[a,b,d,c],[a,c,b,d]]){
  const E=e(p);if(E.some(r=>C(...r)!==z))continue;n++;
  const F=E.flatMap(r=>e(one[z].get(ek(...r))));
  if(new Set(F.map(r=>ek(...r))).size!==12)continue;clean++;
  if(eq11(F.filter(r=>C(...r)===y).reduce((s,r)=>s+wt(...r,y),0)))throw Error("charged four-cycle");
 }
 if(n!==775||clean!==[744,682,620][x])throw Error("four-cycle census");
}
```

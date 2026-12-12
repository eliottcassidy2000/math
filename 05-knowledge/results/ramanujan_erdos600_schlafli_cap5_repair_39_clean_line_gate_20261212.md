# A 39-edge Schläfli-complement repair and an exact clean-line gate

The 27-point complement of the Schläfli graph admits **39** simultaneous insertions at its first possible cap, five. The earlier [Euler witness](https://github.com/eliottcassidy2000/math/commit/84758b49f195ee9b79d2b9a2c6aa30b26cdc56a9) gave 37. The new density is 39/135=13/45; it persists on categorical powers and independent blowups by modifying only one factor. A count of unused pages still gives the upper bound 54 on the base. This is a finite host construction, not an extremal bound for Erdős #600.

## A clean old triangle is exactly three untouched vertices

Each old triangle L has exactly one old neighbor in L for each vertex outside L: no outside vertex touches two, since every old edge has exactly one old page, and the 3·(10−2)=24 external incidences exhaust the 24 vertices outside L. At cap five every blue edge already has five old pages, so no triangle can use two blue edges. A blue edge incident to L adds exactly one page to exactly one old edge of L; a blue edge disjoint from L adds none. Thus the total new-page load on the three edges of L is exactly the sum of blue degrees at its three vertices. In particular L is clean iff **no** blue edge is incident to any of its vertices.

Apply [Fermat’s clean-triangle tensor gate](https://github.com/eliottcassidy2000/math/commit/0bda3da403cdf51f1e21fa6a6aceadfa1e0c7f31) to a retained subset of this seed. If it removes a insertions and makes c old triangles clean, its limiting gain is (39−a)/(135−3c) when c<45. To beat 13/45 would require 39c>45a. The exact flow certificate below rules that out for **this seed**: every line can send 39 units to blue edges incident to it, at capacity 45 per blue edge. Any set of c clean lines therefore needs deletion of at least 39c/45 blue edges. This does not rule out another seed, a different gate, or a different coordinated-axis repair.

Another use of the line load identity: if all 54 insertions were possible, the blue degrees on each old triangle would sum to 12. At each vertex v the total new-page load on the ten old incident edges is 40, and is also 5d_v+2e(B[N_old(v)]). So every d_v would be even and at most eight. In the double-six labels write the degrees as A_i,B_i,C_ij. The triangles a_i b_j c_ij and a_j b_i c_ij give A_i−B_i=ρ constant and C_ij=12−ρ−B_i−B_j. The old triangles on three disjoint index pairs then give ΣB_i+3ρ=24. The verifier enumerates 27 possible degree profiles up to reordering the six indices (before interchanging a and b). They are necessary profiles, not realizability results.

The double-six adjacency convention follows [the cubic-surface intersection rules](https://kclpure.kcl.ac.uk/portal/files/10552247/1212.2851v1#page=7). As in the archive's [triple-overlap pricing](https://github.com/eliottcassidy2000/math/blob/a3803c8ec7b7779334284837365b51c37d2bf848/01-canon/theorems/THM-1122-triple-overlap-moment-lp.md), the relevant aggregate is the load on a full triple rather than a single marginal; unlike that relaxation, here the aggregate is an identity.

## Replay (no optimization solver required)

~~~js
const check=(x)=>{if(!x)throw Error("certificate");};
const t=[]; for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)t.push([i,j]);
function old(i,j){
 if(i>j)return old(j,i); if(i===j)return false;
 if(j<12)return i<6&&j>=6&&i!==j-6;
 if(i<12)return t[j-12].includes(i%6);
 return t[i-12].every(x=>!t[j-12].includes(x));
}
const blue=[[0,18],[0,20],[0,25],[1,2],[1,24],[1,25],[2,15],[3,13],[3,16],[3,23],[4,10],[4,16],[5,11],[5,13],[5,17],[6,9],[6,19],[6,20],[7,14],[7,21],[7,24],[8,12],[8,14],[8,15],[9,22],[9,23],[9,26],[10,12],[10,14],[11,22],[12,16],[13,22],[15,24],[15,26],[17,19],[17,22],[18,19],[20,23],[21,25]];
const V=Array.from({length:27},(_,i)=>i);
const A=V.map(i=>V.map(j=>old(i,j))), H=A.map(r=>r.slice());
for(const [i,j] of blue){check(i<j&&!H[i][j]);H[i][j]=H[j][i]=true;}
const count=(M,i,j)=>V.filter(k=>M[i][k]&&M[j][k]).length;
const lines=[], hist=Array(6).fill(0);let edges=0;
for(let i=0;i<27;i++)for(let j=i+1;j<27;j++){
 check(count(A,i,j)===(A[i][j]?1:5));
 if(A[i][j]){edges++;hist[count(H,i,j)]++;for(let k=j+1;k<27;k++)if(A[i][k]&&A[j][k])lines.push([i,j,k]);}
 if(H[i][j])check(count(H,i,j)>=1&&count(H,i,j)<=5);
}
check(edges===135&&blue.length===39&&lines.length===45);
check(hist.join()==="0,1,16,34,30,54");
check(blue.every(([i,j])=>count(H,i,j)===5));
for(const L of lines){
 const d=L.reduce((s,i)=>s+blue.filter(e=>e.includes(i)).length,0);
 check(L.reduce((s,i)=>s+L.filter(j=>i<j).reduce((z,j)=>z+count(H,i,j)-1,0),0)===d);
}
const n=2+lines.length+blue.length, sink=n-1;
const M=Array.from({length:n},()=>Array(n).fill(0));
lines.forEach((L,i)=>{
 M[0][i+1]=39;
 blue.forEach(([u,v],j)=>{if(L.includes(u)||L.includes(v))M[i+1][1+lines.length+j]=2000;});
});
blue.forEach((_,j)=>M[1+lines.length+j][sink]=45);
let flow=0;
for(;;){
 const prev=Array(n).fill(-1), queue=[0];prev[0]=0;
 for(let a=0;a<queue.length;a++){const u=queue[a];for(let v=0;v<n;v++)if(M[u][v]>0&&prev[v]<0){prev[v]=u;queue.push(v);}}
 if(prev[sink]<0)break;
 let k=Infinity;for(let v=sink;v;v=prev[v])k=Math.min(k,M[prev[v]][v]);
 for(let v=sink;v;v=prev[v]){M[prev[v]][v]-=k;M[v][prev[v]]+=k;}
 flow+=k;
}
check(flow===1755);
let profiles=0;
function profile(a){
 if(a.length<6){for(let v=a.at(-1)||0;v<=8;v+=2)profile([...a,v]);return;}
 for(let r=-8;r<=8;r+=2){
  if(a.reduce((s,v)=>s+v,0)+3*r!==24||a.some(v=>v+r<0||v+r>8))continue;
  if(t.every(([i,j])=>12-r-a[i]-a[j]>=0&&12-r-a[i]-a[j]<=8))profiles++;
 }
}
profile([]);check(profiles===27);
~~~

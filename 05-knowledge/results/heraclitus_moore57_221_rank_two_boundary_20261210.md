# The 220-edit Moore equality is impossible: the bound rises to 221

[Gauss's all-support 220 theorem](https://github.com/eliottcassidy2000/math/commit/6b2e310e) leaves equality only with ten touched branches, each of incident cost exactly 44. Each source has 7–9 broken tables and 47 untouched readers. We close that case. This is still a distance lower bound for the common marked-edge eight-symbol triple template, **not** a proof of Moore-57 nonexistence.

Use $z_j=(B_{ji}-C_{ji})x$ on the receiving branches of a fixed source and the untouched output readouts of the linked proof. Each is an actual reader, and each transport uses a native point permutation. Different raw slots from different tables can collide in at most one untouched row (no squares). The squared norm of true centered transport is at most 64; its restriction between the touched and untouched branches is at most $225/4$ in squared norm, as in Gauss's proof.

## 1. The rank-two equality planes

The centered triple reader has second support weight 44 and third weight 48. At cost 44 any rank-two output must have all 44 raw positions disjoint. Its set of 12 common zeros has one of three orbits under permutations of the eight labels. The accompanying finite enumeration extends a pair of normalized zero triples in each of the three intersection charts to a rank-five row span. A size-12 zero set over the rationals must appear in this enumeration after reduction modulo 101: rank cannot increase, and any lower-rank set can be extended to rank five by adding triple rows. The resulting 12-sets are then tested by literal label permutations, so no assumption of equality of rational and finite-field ranks is needed for this exhaustiveness.

Here are point-coordinate bases for the three representatives in enumeration order:
\[
\begin{array}{c|r|l|l}
&\text{orbit size}&\text{first vector}&\text{second vector}\\\hline
1&210&(-1,1,0,0,0,0,0,0)&(0,0,0,0,0,0,1,-1)\\
2&420&(1,-1/2,-1/2,-1/2,-1/2,1,0,0)&(0,0,0,0,0,0,1,-1)\\
3&840&(1,-1,0,0,-1,1,0,0)&(0,-1,1,1,-1,0,1,-1).
\end{array}
\]
These vectors are centered, independent and give exactly the displayed 12-sets when both triple evaluations vanish, checked directly by summation. In type 2 the 44 nonzero evaluation functionals include $(3/2,0)$ and $(1,0)$; in type 3 they include $(0,-2)$ and $(0,3)$. Those are nontrivially proportional through different magnitudes. But all raw moved-row functionals on the source are differences of distinct Boolean triple indicators in centered point coordinates. Their nonzero coefficients are $\pm1$, so proportional raw differences can have ratio only $1$ or $-1$. Since the rank-two readout is disjoint, types 2 and 3 are impossible.

## 2. The disjoint-pair plane cannot be read

In type 1 the raw functionals consist of the two independent directions $A,B$ and their signed sums and differences. Both $A+B$ and $A-B$ occur, so the point-coordinate supports of $A$ and $B$ must be disjoint; otherwise one of these sums has a coefficient of size two. Each direction is a signed difference of two disjoint sets of equal size, say $d_A$ and $d_B$ on each side, and $d_A+d_B\le3$ because a triple difference uses at most six labels. In the rank-two reading each direction, evaluated separately, has exactly 30 active raw positions; their intersection has size 16 (one label from each point pair, and one of four remaining labels).

Choose the input on which $A=1$ and $B=0$. Write $r_j$ for the **effective** active count on table $j$, not its whole discrepancy cost. The effective count is even, the total is 30, and the active values are $\pm1$, with equal signs within each table. After using its comparison point permutation to identify output labels, a discrepancy cycle lies in a translate of the span of $A,B$ on Boolean triples. Such a translate contains at most a two-by-two rectangle: the two directions have disjoint supports and each coefficient can take just two consecutive values. All four corners are present exactly when the triple contains either full side of $A$ and either full side of $B$, and fills its remaining places from the untouched labels. There are therefore at most
\[
                         s=\binom{8-2d_A-2d_B}{3-d_A-d_B}
\]
rectangles per table. Other orbits cannot contribute to a $B$ coefficient in the point transpose of the evaluated raw word. In fact if both directions vary in an orbit, the disjoint supports make the fourth Boolean corner legal as well; on each $B$-level the two $A$-levels have opposite possible nonzero signs. Thus the point transpose of $z_j$ is $-(r_j/2)A+b_j B$ with $|b_j|\le\min(s,r_j/2)$ (an overall sign is immaterial). To see the coefficient of $A$, fix the zero and one levels of $A$ in each orbit: active values are positive on level zero and negative on level one, with balanced total in that orbit. The reader Gram factor 15 gives
\[
       \|\Pi z\|^2\le
       \sum_j\frac{d_A r_j^2/2+2d_B\min(s,r_j/2)^2}{15}.
\]

The exterior nonzero readings on this input must be signed point-pair words: the raw absolute norm is only 30 and a nonzero reader occupies at least 30. In particular all 30 active positions are disjoint in each nonzero row. If $m=\max r_j$, there are at least $32+m/2$ such rows by counting opposite mates of a spike in the largest table. The exterior energy is at least $30(32+m/2)$.

* If one direction has $d_A=2$, use it as $A$. Then $d_B=1$, $s=1$, and $r_j\le8$ (the active input triples contain one full two-label side of $A$). If $m\le6$, the energy upper bound is $64(180+18)/15<30\cdot32$. If $m=8$, $\sum r_j^2\le 8^2+8^2+8^2+6^2=228$. The upper bound is $64(228+18)/15<30\cdot36$. Both contradict the exterior lower bound.
* Otherwise $d_A=d_B=1$. If one direction has $16\le m<30$, its largest table agrees with a full signed point-pair word at all its $m$ active positions; this is because changing that coordinate swaps the two marked labels, even if the other bit is also switched. Each nonzero exterior output agrees at those $m$ separately transported locations and hence must be that full word: two distinct signed point-pair words agree nontrivially on at most 15 slots. An active slot of a smaller table then needs to meet a missing position of the full word in every nonzero row, impossible with at most $30-m$ such partners and the no-square rule. If one direction has $m=30$, all 16 active positions common to the two directions lie in that table; the other direction therefore has $m\ge16$. It cannot also have all 30 in that same table, since the union would put all 44 raw positions in one table. It is then in the already excluded range. Hence both directions have $m\le14$. With $s=4$ the integer partition check below compares $30(32+m/2)$ to $64\sum_j[r_j^2+4\min(4,r_j/2)^2]/30$; no list survives.

## 3. If there is no rank-two readout

Every nonzero map uses a line accounting for at least $60-44=16$ singly read positions, so at most two lines occur. If two occur, choose input killing one line but not the other and generic away from all nonparallel raw functionals. At most 28 raw entries survive, and after changing sign a positive position has at most 13 negative candidates in *other* tables: each table's raw sum is zero. A fixed such position must meet a distinct negative at every zero output on this input. Thus the number of rows of the killed type plus the number of identically zero rows is at most 13. Doing this for both lines would account for at most 26 of the 47 rows, impossible. If there is only one line, the same kernel test excludes any raw functional off it. Hence all raw functionals are parallel.

Here costs $r_j$ are the original positive even table costs summing to 44, with 7–9 parts and caps 30,8,2 according to swap type $d=1,2,3$. Write $S=\sum r_j^2$, $a=47-44/2+m/2$. With the exact parity and collision energy argument of [the ten-source proof](https://github.com/eliottcassidy2000/math/commit/39977d3f32a64e0bba2768a67e2d593521191046), the total energy is a multiple of 30 and lies between
\[
          \max(30a,47\cdot44-44^2/2+S/2) \quad\text{and}\quad 15dS/8.
\]
The upper bound uses the exterior squared norm $225/4$. The check leaves only $d=1$ with $m=28$ or 30. At a norm-30 row there are just seven cancelling sign pairs; the largest table agrees in at least $m-7>15$ positions with its full word. This is because each inconsistent largest-table site consumes at least one opposite-sign cancellation pair at a distinct output position. The output must again be that full word. There are at least $2a-\lfloor(15dS/8)/30\rfloor$ norm-30 rows, since every other nonzero norm is at least 60. A fixed small-table position can meet a missing position of the full word or another small-table position in at most $29+44-2m$ rows. The check finds the former strictly larger in every surviving partition. This finishes the exclusion at cost 44.

## Replays

The orbit enumeration (independent of both partition checks):
```javascript
const p=101, a=[];
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let k=j+1;k<8;k++){
  const t=[i,j,k];
  a.push([t.join(""),Array.from({length:7},(_,l)=>+t.includes(l)- +t.includes(7))]);
}
const mod=x=>(x%p+p)%p;
const inv=Array.from({length:p},(_,i)=>{
  for(let j=1;j<p;j++)if(i*j%p===1)return j;
  return 0;
});
function reduce(v,b){
  v=v.slice();
  for(const [u,j] of b){const c=v[j];if(c)for(let k=j;k<7;k++)v[k]=mod(v[k]-c*u[k]);}
  return v;
}
function add(v,b){
  const x=reduce(v,b),j=x.findIndex(y=>y!==0);
  if(j<0)return null;
  return [...b,[x.map(y=>mod(y*inv[mod(x[j])])),j]].sort((a,b)=>a[1]-b[1]);
}
const zs=new Set();for(const t of ["345","034","013"]){
  const b=add(a.find(x=>x[0]===t)[1],add(a[0][1],[]));let peak=0,n=0;
  for(let i=0;i<56;i++){
    const u=add(a[i][1],b);if(!u)continue;
    for(let j=i+1;j<56;j++){
      const v=add(a[j][1],u);if(!v)continue;
      for(let k=j+1;k<56;k++){
        const w=add(a[k][1],v);if(!w)continue;n++;
        const z=a.filter(x=>reduce(x[1],w).every(y=>y===0)).map(x=>x[0]);peak=Math.max(peak,z.length);if(z.length===12)zs.add(z.join(","));
      }
    }
  }
  console.log(t,n,peak);
}
const stats={};for(const z of zs){const v=Array(8).fill(0);for(const t of z.split(','))for(const i of t)v[+i]++;const k=v.sort().join(',');(stats[k]??=[]).push(z);}function perms(a) {
  if (!a.length) return [[]];
  return a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[v,...p]));
}
const ps=perms([0,1,2,3,4,5,6,7]), left=new Set(zs);
const reps=[];
while(left.size){
  const r=left.values().next().value, tt=r.split(",").map(x=>[...x].map(Number));
  const orb=new Set(ps.map(q=>tt.map(t=>t.map(i=>q[i]).sort().join("")).sort().join(",")));
  let n=0; for(const y of orb) if(left.delete(y)) n++;
  reps.push([r,orb.size,n]);
}
console.log(reps);
if(reps.length!==3 || reps.map(r=>r[1]).sort((a,b)=>a-b).join(",")!=="210,420,840")
  throw Error("orbit certificate");
```

The two finite inequalities:
```javascript
function parts(n,m,a=[]){
  if(!n)return [a];const b=[];
  for(let j=2;j<=Math.min(n,m);j+=2)b.push(...parts(n-j,j,[...a,j]));
  return b;
}
for(const r of parts(30,14).filter(r=>r.length<=9)){
  const U=r.reduce((s,x)=>s+x*x+4*Math.min(4,x/2)**2,0);
  if(64*U>=900*(32+r[0]/2))throw Error("rank two");
}
let n=0;
for(const d of [1,2,3])for(const r of parts(44,[0,30,8,2][d])){
  const k=r.length,m=r[0];
  if(k<7||k>9)continue;
  const S=r.reduce((s,x)=>s+x*x,0), a=25+m/2;
  const L=Math.max(30*a,47*44-44*44/2+S/2);
  if(240*Math.ceil(L/30)>15*d*S)continue;
  if(d!==1||m-7<=15||2*a-Math.floor(d*S/16)<=73-2*m)
    throw Error("rank one");
  n++;
}
if(n!==6)throw Error("partition census");
```

# Counting optimal fixed Paley(37) banks: four allocation boxes

December 12, 2026. The [exact cost theorem](https://github.com/eliottcassidy2000/math/commit/d98b5a3c6c48202133c74814c02363f195194acf) leaves open how many optimal banks attain the cost. For **every demand \(D\ge4\)** here are both counts: distinct multiplicity vectors and orbits under dilating the offsets. This takes the ownership issue from the [pinned Smith discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797033877369699) in a different direction: in this Paley model the hidden allocation of the baseline has just three coordinates, so the optimum has an exact polynomial census.

Write \(P(n)=\binom n2\) for \(n\ge2\) and zero for \(n<2\).

* For even demand \(D=2m\ge4\), the bank count is \(N=P(\lfloor m/2\rfloor+2-(m\bmod2))\). The dilation orbit count is \((N+2\,1_{3\mid m})/3\).
* For odd demand \(D=2m+1\ge5\), put \(m=2k+\epsilon\). There are four types with the following counts **per slack profile**, and numbers of rotated slack profiles:
  
  | type | rotated profiles | \(m\) even | \(m\) odd |
  |---|---:|---:|---:|
  | I | 9 | \(P(k+1)\) | \(P(k+1)\) |
  | II | 18 | \(P(k-1)\) | \(\max(0,P(k+1)-3)\) |
  | III | 18 | \(P(k)\) | \(P(k+1)\) |
  | IV | 18 | \(P(k)\) | \(P(k+1)\) |

  Sum the four counts for the dilation orbit count. Multiply by the middle column before summing for the bank count. For example demands 5, 7, 9, 11 have respectively \(9,45,63,135\) banks in \(1,3,4,9\) dilation orbits.

Thus the optimal bank is not rigid as at Paley(19). For sufficiently large odd demand, the bank count is a quadratic quasipolynomial with leading coefficient \(63/32\) in \(D\); for even demand the bank count has leading coefficient \(1/32\). The three small demands with exceptional costs are not covered by this census.

## Even demand

Use the cyclic indexing in the cost theorem. Equality in the orbit bound forces a 3-periodic bank with multiplicities \(u_0,u_1,u_2\), sum \(m\). A support with class-count pattern \((0,4,4)\) forces \(u_0\le\lfloor m/2\rfloor\). Its cyclic rotations give the other two upper bounds, and the list of patterns in the replay shows these suffice. Indeed the only other patterns with an entry below 2 are rotations of \((1,4,4)\), which are weaker for nonnegative \(u\). Count deficits from the upper bound: their total is \(3\lfloor m/2\rfloor-m\), so each is automatically at most \(\lfloor m/2\rfloor\). The resulting triangle gives \(N\). Dilation rotates the three multiplicities, and its nontrivial rotations have a fixed point exactly when \(3\mid m\).

## Odd demand

The optimum is \(3D+1\). The previous certificate enumerates all orbit slack vectors \(y\) with total six, rotates one positive coordinate to zero, and solves the first sixteen readings after fixing \(x_0=x_1=0\). Each signed residual \(x\) satisfies \(Ax=\mathbf1+y\). Filtering by the second hard orbit and taking canonical rotations leaves exactly four \(y\) orbits of lengths 9, 18, 18, 18. Both the representatives \(x,y\) and the exhaustiveness check are in the replay.

Fix one of those \(y\). The actual banks are \(w_i=x_i+u_{i\bmod3}\) with \(\sum_c u_c=m\). A pair with support \(S\), and with \(n_c\) support positions in class \(c\), gives the bound
\[
 n\cdot u\ \ge\ 2m+\max_{S'\text{ of class count }n}\left(1-\sum_{i\in S'}x_i\right).
\]
Combine nonnegativity and the \((4,2,2)\)-type constraints to get a lower bound \(L\), and the \((0,4,4)\)-type constraints to get a cap \(k+C_\epsilon\), coordinatewise. The exact boxes are:

| type | \(L\) | \(C_0\) | \(C_1\) |
|---|---|---|---|
| I | \(0,0,0\) | \(0,0,-1\) | \(0,0,0\) |
| II | \(2,1,3\) | \(-1,-2,0\) | \(0,-1,1\) |
| III | \(1,1,1\) | \(-1,-1,0\) | \(0,0,0\) |
| IV | \(1,0,2\) | \(-1,-1,0\) | \(0,-1,1\) |

The extra patterns, up to permutation, are \((1,4,4),(2,4,4),(3,3,4)\), with residual right-hand constants at most 5, 4, 2 respectively. The \((2,2,2)\) row is already paid. Since \(0\le u_i\le m/2+1\), these extra patterns are automatic for \(m\ge16\): above the baseline \(2m\) the three guaranteed margins are \(m/2-3,m-2,m\). The replay checks exact box equivalence below that threshold too. Thus the boxes describe all demands, not only fitted quasipolynomials.

Count deficits \(v_i=k+C_{\epsilon,i}-u_i\) with sum \(k+\sum C_{\epsilon,i}-\epsilon\). The upper bounds on deficits are automatic except in type II at odd \(m\): the sum is \(k-1\), and each deficit is capped at \(k-2\). For \(k\ge2\) this excludes the three pure-coordinate allocations; the smaller case has no solutions. This proves the table. Type I has the same stabilizer on \(x\) and \(y\): rotation by nine fixes \(x\) and every 3-periodic assignment. The other \(y\)'s have trivial stabilizer. Thus no two allocations over the chosen \(y\) are identified by dilation, and there is no division by a guessed generic orbit size.

## Archive draws

* [Two-term Burnside counts on the merged metagraph](https://github.com/eliottcassidy2000/math/commit/4d1943bd8cc9d84ea552832b6a666c3fbb11c8ee): count the short orbit independently, rather than dividing by the full clock.
* [Minimum clock caps by simplex enumeration](https://github.com/eliottcassidy2000/math/commit/5fdf81c84f84ed7aa4aae6c3f231567ed9b37acd): change coordinates to deficits from the cap and count the remaining simplex.
* [Binary fork packing and exhaustive allocations](https://github.com/eliottcassidy2000/math/commit/6f7ea2aaa6a505b0df5d7413e28e40849da6e729): verify that every available allocation, not just one minimum-cost winner, survives the secondary constraints.

## Self-contained Node.js replay

```javascript
function gen(p){let Q=(p-1)/2, chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<=Q;i++)chi[i*i%p]=1;
let cyc;for(let g=2;g<p;g++){cyc=[];for(let a=1,i=0;i<Q;i++,a=a*g%p)cyc.push(Math.min(a,p-a));if(new Set(cyc).size===Q)break;}
let arr=[];for(let i=0;i<=Q;i++)for(let j=i+1;j<=Q;j++)arr.push(cyc.map((a,k)=>[a,k]).filter(([a])=>chi[(a*a-i*i+p*p)%p]*chi[(a*a-j*j+p*p)%p]===-1).map(([a,k])=>k));
let ds=[...new Set(arr.map(a=>a.length))].sort((a,b)=>a-b);let min=arr.filter(a=>a.length===ds[0]);let S=min[0];let orbit=[...new Set(S.length?cyc.map((_,t)=>S.map(x=>(x+t)%Q).sort((a,b)=>a-b).join()):[])];
let classes=0,K=new Set(min.map(a=>a.join()));while(K.size){classes++;let a=K.values().next().value.split(',').map(Number);for(let t=0;t<Q;t++)K.delete(a.map(x=>(x+t)%Q).sort((a,b)=>a-b).join());}return {p,Q,cyc,S,ds,classes,orbit:orbit.length,arr};}
const {Q,S,arr,cyc}=gen(37);
const B=[[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2],[-10,-1,1,-7,2,4,-4,5,7,-3,6,6,-4,3,3,-7,-2,-2],[3,-2,-2,1,-2,-2,1,-2,-2,3,-2,0,3,0,0,3,2,0],[3,0,-2,1,-2,-2,1,-2,-2,1,0,-2,3,0,0,3,0,2],[-7,-1,1,-6,0,2,-3,3,5,-2,4,6,-3,3,3,-4,-2,-2],[6,-2,-2,4,-4,-4,2,-4,-4,4,-4,-2,6,-2,0,6,2,0],[6,0,-2,4,-2,-4,2,-4,-4,2,-2,-4,4,0,-2,6,0,2],[-4,-1,1,-3,0,2,-2,1,3,-1,2,4,-2,1,3,-3,-2,-2],[7,0,-2,5,-2,-4,3,-4,-6,3,-4,-4,5,-2,-2,7,2,0],[7,0,0,5,-2,-2,3,-4,-4,1,-4,-4,3,-2,-2,5,0,2],[-5,1,1,-2,2,2,-1,3,3,-2,2,2,-3,1,1,-4,-2,-2],[6,0,0,4,0,-2,2,-2,-4,2,-4,-4,2,-2,-2,4,2,0],[4,2,0,4,0,0,2,-2,-2,0,-2,-4,0,-2,-2,2,0,2],[-8,1,3,-5,4,4,-2,5,5,-3,4,4,-6,1,1,-7,-2,-2],[3,0,0,3,0,0,1,0,-2,1,-2,-2,1,-2,-2,1,2,0],[1,2,0,1,2,0,1,0,0,-1,0,-2,-1,0,-2,-1,0,2],[-11,1,3,-8,4,6,-5,7,7,-4,6,6,-7,3,3,-10,-2,-2]];
const ck=(b,s)=>{if(!b)throw Error(s);};
const read=(w,s)=>s.reduce((t,i)=>t+w[i],0);
const A=Array.from({length:Q},(_,i)=>S.map(j=>(i+j)%Q));
const M=Array.from({length:Q},(_,i)=>i<16?A[i]:[i-16]);
ck(Q===18&&String(S)==="4,5,8,12,15,16","orbit");
ck(A.every(s=>[0,1,2].every(c=>s.filter(i=>i%3===c).length===2)),"kernel");
for(let i=0;i<Q;i++)for(let j=0;j<Q;j++)ck(M[i].reduce((t,k)=>t+B[k][j],0)===2*(i===j),"exact inverse");
const hard=arr.filter(s=>s.length===6);
ck(hard.every(s=>[0,1,2].every(c=>s.filter(i=>i%3===c).length===2)),"hard balance");
const periodOne=cyc.map((_,i)=>+(i%3===0));
for(let c=0;c<3;c++)ck(arr.some(s=>s.every(i=>i%3!==c)),"demand-two tight bank fails");
const seeds=[
 [1,6,[1,2,8,5,3,6]],
 [2,8,[1,2,8,16,6,12,11,15]],
 [3,11,[1,2,4,8,16,5,10,3,6,12,7]],
 [4,12,[1,2,8,16,10,17,6,12,11,15,14,9]],
 [6,18,cyc]
].map(([D,H,w])=>[D,H,cyc.map(t=>+w.includes(t))]);
for(let D of [5,7])seeds.push([D,3*D+1,{"5":[0,1,1,1,1,1,1,1,1,0,1,1,1,1,1,1,1,1],"7":[1,1,1,2,1,1,2,1,1,1,1,1,2,1,1,2,1,1],"9":[0,2,2,1,2,2,1,2,2,0,2,2,1,2,2,1,2,2],"11":[1,2,2,2,2,2,2,2,2,1,2,2,2,2,2,2,2,2],"13":[0,3,3,1,3,3,1,3,3,0,3,3,1,3,3,1,3,3],"15":[1,3,3,2,3,3,2,3,3,1,3,3,2,3,3,2,3,3]}[D]]);
for(let [D,H,w] of seeds)ck(w.reduce((a,b)=>a+b,0)===H&&arr.every(s=>read(w,s)>=D),"seed "+D);
let subsets=0;
for(let mask=0;mask<1<<Q;mask++){
 const w=cyc.map((_,i)=>(mask>>i)&1);
 if(w.reduce((a,b)=>a+b,0)!==5)continue;
 subsets++;ck(arr.some(s=>read(w,s)===0),"five-set");
}
const profiles=new Set();
let total=0,balanced=0,retained=[0,0],feasible=[0,0];
const y=Array(Q).fill(0);
function walk(j,b){
 if(j===Q){
  if(b)return;total++;
  const sums=[0,0,0];y.forEach((v,i)=>sums[i%3]+=v);
  if(sums.some(s=>s!==2))return;
  balanced++;
  for(let r=0;r<2;r++){
   const rhs=y.slice(0,16).map(t=>r+t).concat([0,0]);
   const x=B.map(s=>s.reduce((t,v,k)=>t+v*rhs[k],0)/2);
   if(x.some(t=>!Number.isInteger(t)))continue;
   if(A.some((s,i)=>read(x,s)!==r+y[i])||hard.some(s=>read(x,s)<r))continue;
   retained[r]++;
 if(r===1)profiles.add(y.map((_,i)=>y.slice(i).concat(y.slice(0,i)).join('')).sort()[0]);
   const L=[0,1,2].map(c=>-Math.min(...x.filter((_,i)=>i%3===c)));
   for(let a=L[0];a<=1-L[1]-L[2];a++)for(let b=L[1];b<=1-a-L[2];b++){
    const w=x.map((t,i)=>t+[a,b,1-a-b][i%3]);
    if(arr.every(s=>read(w,s)>=r+2))feasible[r]++;
   }
  }
  return;
 }
 for(let v=j===0?1:0;v<=b;v++){if(j===Q-1&&v!==b)continue;y[j]=v;walk(j+1,b-v);}
}
walk(0,6);
ck(subsets===8568&&total===26334&&balanced===2646&&String(retained)==="23,21"&&String(feasible)==="0,0","census");
console.log({subsets,total,balanced,retained,feasible});
const reps=[{"y":[1,1,1,0,0,0,0,0,0,1,1,1,0,0,0,0,0,0],"x":[0,0,0,0,0,1,0,0,1,0,0,0,0,0,1,0,0,1],"p":9},{"y":[1,1,1,0,0,0,1,0,0,0,1,0,0,0,1,0,0,0],"x":[0,0,-2,-1,1,-1,0,1,0,1,2,0,1,2,0,0,1,-1],"p":18},{"y":[1,1,0,0,0,1,0,1,0,0,0,1,0,0,0,1,0,0],"x":[0,0,-1,0,0,0,0,0,0,1,1,0,1,1,0,1,0,0],"p":18},{"y":[1,1,0,0,1,0,0,0,1,0,0,0,1,0,1,0,0,0],"x":[0,0,-1,0,1,-1,1,1,0,1,1,0,1,1,-1,0,1,-1],"p":18}];
const floors=[[0,0,0],[2,1,3],[1,1,1],[1,0,2]];
const caps=[[[0,0,-1],[0,0,0]],[[-1,-2,0],[0,-1,1]],
 [[-1,-1,0],[0,0,0]],[[-1,-1,0],[0,-1,1]]];
const P=n=>n>=2?n*(n-1)/2:0;
for(let t=0;t<4;t++){
 const {x,y,p}=reps[t], rot=y.map((_,i)=>y.slice(i).concat(y.slice(0,i)).join(''));
 ck(profiles.delete(rot.slice().sort()[0])&&new Set(rot).size===p,"profile rotation");
 ck(A.every((s,i)=>read(x,s)===1+y[i]),"representative");
 if(t===0)ck(x.every((z,i)=>z===x[(i+9)%18]),"period 9");
 const record=new Map();
 for(let s of arr){
  const n=[0,1,2].map(c=>s.filter(i=>i%3===c).length), key=n.join('');
  record.set(key,Math.max(record.get(key)??-Infinity,1-read(x,s)));
 }
 for(let m=0;m<32;m++){
  const k=m>>1,e=m%2, L=[0,1,2].map(c=>-Math.min(...x.filter((_,i)=>i%3===c)));
  for(let i=0;i<3;i++){
   const n=[2,2,2];n[i]=4;ck(Math.max(L[i],Math.ceil(record.get(n.join(''))/2))===floors[t][i],"floor");
   n.fill(4);n[i]=0;ck(Math.floor((2*m-record.get(n.join('')))/4)===k+caps[t][e][i],"cap");
  }
  for(let [p,b] of record){
   const n=p.split('').map(Number), l=[...new Set(n)].sort((a,b)=>a-b).join('');
   if(l==='04'||l==='24'&&n.filter(v=>v===4).length===1||l==='2')continue;
   ck((l==='14'&&b<=5)||(l==='24'&&b<=4)||(l==='34'&&b<=2),"extra row bound");
  }
  let count=0;
  for(let a=L[0];a<=m-L[1]-L[2];a++)for(let b=L[1];b<=m-a-L[2];b++){
   const u=[a,b,m-a-b],w=x.map((z,i)=>z+u[i%3]);
   const actual=arr.every(s=>read(w,s)>=2*m+1);
   const box=u.every((v,i)=>v>=floors[t][i]&&v<=k+caps[t][e][i]);
   ck(actual===box,"box equivalence");
   count+=actual;
  }
  const expected=e===0?[P(k+1),P(k-1),P(k),P(k)][t]:
      [P(k+1),Math.max(0,P(k+1)-3),P(k+1),P(k+1)][t];
  ck(count===expected,"allocation count");
 }
}
ck(profiles.size===0,"all slack orbits exhausted");
console.log("All four allocation polytopes and orbit formulas verified.");
```

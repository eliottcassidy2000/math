# Paley(37): exact fixed banks from a singular hard orbit

December 12, 2026. In the fixed Paley reader with free erasures, demand \(D=2e+1\) means each pair must have at least \(D\) opposite nonzero probe signs, with repetitions counted. The full integer-demand answer at 37 is:
\[
 \begin{array}{c|ccc|c}
 D&1&2&3&D\ge4\\ \hline
 F_{37}(D)&6&8&11&3D+(D\bmod2).
 \end{array}
\]
Unlike the [invertible hard orbit at 31](https://github.com/eliottcassidy2000/math/commit/57f79ea0fec8b2f02325d4d69315d3a0a76d3655), the hard incidence operator here has a two-dimensional nullspace. A three-slot clock in that kernel lets every sufficiently large even demand attain the fractional bound, although demand two misses it by two probes. This is a fully explicit case of the [eventual-period distinction](https://github.com/eliottcassidy2000/math/commit/687d19c341cc3756265d7727cd15ff841dac5f6c); the period is two, not the minimum separation size six.

## Tight and almost-tight banks

Put the 18 nonzero offsets mod sign in powers-of-two order:
\[
 1,2,4,8,16,5,10,17,3,6,12,13,11,15,7,14,9,18.
\]
A hard support is \(S=\{4,5,8,12,15,16\}\) in zero-based positions. All translates are present and every pair support has size at least six. Orbit summation makes the fractional lower bound \(3D\). All hard supports use two positions in each of the three residue classes mod 3.

Let \((Aw)_i=\sum_{s\in S}w_{i+s}\), with indices mod 18. Those balanced classes give a two-dimensional kernel of 3-periodic vectors whose three values sum to zero. Take the first 16 rows of \(A\), and append two rows reading \(w_0,w_1\). The resulting square matrix \(M\) is invertible: the replay checks \(MB=2I\) with a supplied integer matrix \(B\). Thus the displayed periodic vectors are the entire kernel. If the bank has size \(3D\), every row is tight. It follows that \(w\) is 3-periodic with the three multiplicities summing to \(D/2\). In particular odd \(D\) cannot attain the bound. At \(D=2\) the only nonnegative tight candidates are indicator vectors of a single residue class, and all three miss some other pair.

For excess one, the slack on the selected orbit sums to 6. Rotate it so \(y_0>0\); then there are \(\binom{22}{17}=26334\) cases. The slack totals in each of the three residue classes have to equal 2: each class of orbit rows uses every offset exactly twice, by the same balance property. This leaves 2646 cases. For demand \(D=r+2\), \(r=0,1\), subtract one class indicator to obtain a signed residual solution of \(Ax=r\mathbf1+y\). Gauge its first two entries to zero by a unique **integer** vector in the kernel. Apply \(B/2\) to the first 16 target entries together with \(0,0\) for the gauges. Reject nonintegers or any missed hard row. The replay keeps 23 cases at \(r=0\) and 21 at \(r=1\).

All actual banks with this slack are now \(x_i+u_{i\bmod3}\) with \(u_0+u_1+u_2=1\). Nonnegativity puts a lower bound on each \(u_c\), giving a finite triangle of integer points. Not one of these points satisfies every pair at demand 2 or 3. This rules out excess one at both initial demands, without confusing the relaxed signed lattice with a nonnegative bank.

## Seeding the exact answer

At \(D=1\), the 8568 five-subsets all miss some pair, which also excludes multisets of five or fewer. The replay supplies banks at demands \(1,2,3\) of costs \(6,8,11\). For the unbounded part it suffices to check these seeds:
\[
 (D,H)=(4,12),(6,18),(5,16),(7,22).
\]
Every even demand at least four is a nonnegative combination of 4 and 6. Every odd demand at least five is either 5 or 7 plus a nonnegative multiple of 4. Concatenation gives the formula because the separation guarantees add. There is no growing-demand search. In particular actual paid-lie costs are 6 at zero lies, 11 at one lie, and \(6e+4\) at every \(e\ge2\).

## Archive draws

* [Pinned Smith paths and rare repairs](https://github.com/eliottcassidy2000/math/commit/3b6e6a47eeabc417213196fa98e0d374019d8e7d): pin the singular directions first, then look for the finite repair within that fiber.
* [Van der Corput discrepancy and residue balancing](https://github.com/eliottcassidy2000/math/commit/2b8f716dd132e0d5e1a2dbf9293014479c22880f): distinguish exact balance across residue classes from getting the total right.
* [Tournament cycle-cover analysis](https://github.com/eliottcassidy2000/math/commit/4e1e45ec8bc91b220c5a3ffa2469a9d532db823d): retain the full support incidence rather than inferring feasibility from its row sizes alone.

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
```

# The four Klein-seam observations have different noisy secant budgets

In the [span-21 Klein-four seam](https://github.com/eliottcassidy2000/math/blob/a7d4517f8e328525965fad71ecbf7c6da8fed615/research/nemenyi-gilbreath-hidden-terminal-klein-four-seam.md), fixing a fourth-row label leaves four paths indexed by the prefix bits x,y. Keep history 3343 and read any physical interval between named points of the path. Each report is an exact integer unless it is faulty. Distinct intervals are distinct slots, with independent faults on the reports rather than permanent endpoint corruption.

**The label itself changes the budget.** For 0012002, correcting one wrong report needs **five** distinct secants, fixed or adaptive. For each of 0012020, 0012222 and 0012200 it needs **four**. The numbers of minimum fixed banks are respectively 80,640, 1,088, 1,088 and 1,156.

The moving positions are the four indexed points 5,6,9,10, measured from the start of the common history. After fixing the label they carry x,y,x,y, with the last two possibly complemented. Each displacement is exactly four physical units. A secant is constant, reads one bit, or reads x+y or x−y up to an affine numerical change. The exact multiplicities of x,y,difference,sum are
```
(16,16,4,0), (16,17,2,2), (17,16,2,2), (17,17,2,2).
```
The difference report fails to separate only the 00–11 diagonal; the sum report fails only on the other diagonal. Both separate all four edges. This is why the first observation, with only one mixed partition available, costs an extra report.

For distance d, let a,b,c,e count the four report types above. The minimum distance is min(a+c+e,b+c+e,a+b+c,a+b+e). Optimizing under the displayed multiplicity bounds gives the exact distinct-interval frontier:
* First label: ceil(3d/2) through d=8, then 2d−4 through d=20.
* Other labels: ceil(4d/3) through d=7, then 2d−4 through d=20 (through d=21 for 0012200).
Beyond those endpoints the required distance is impossible, even with all slots.

The one-fault adaptive lower bounds use the finite recursion in the replay. It tracks each candidate's remaining error allowance and removes every queried slot from its type inventory. At every node it considers all currently legitimate answers and one symbol representing any other integer answer, since all such answers have the same effect. A query succeeds only when every answer branch succeeds. This analysis concerns noisy mathematical observations of finite tuples, not information available from a prime theorem.

```js
const P=["335","353","515","533"],S=["1333","1351","1513","1531"];
for(let k=0;k<4;k++){
 const D=P.map((p,i)=>{let x=0;return [x,...Array.from("3343"+p+S[i^k],g=>x+=2*+g)]});
 const T=new Map();for(let i=0;i<12;i++)for(let j=i+1;j<12;j++){
  const r=D.map(x=>x[j]-x[i]),w=r.map(x=>r.indexOf(x)).join("");
  T.set(w,(T.get(w)||0)+1);
 }
 const B=[...T].filter(([x])=>x!=="0000").map(([x,n])=>[Array.from(x,Number),n]);
 const best=Array(23).fill(Infinity), ways=Array(23).fill(0);
 function choose(n,k){let v=1;for(let i=1;i<=k;i++)v=v*(n+1-i)/i;return v}

 function scan(j,v,n,c){
  if(j===B.length){
   let d=Infinity;
   for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)d=Math.min(d,v.reduce((s,t,i)=>s+t*(B[i][0][a]!==B[i][0][b]),0));
   for(let i=1;i<=Math.min(d,23);i++)if(n<best[i-1]){best[i-1]=n;ways[i-1]=c;}else if(n===best[i-1])ways[i-1]+=c;return;
  }
  for(let t=0;t<=B[j][1];t++)scan(j+1,[...v,t],n+t,c*choose(B[j][1],t));
 }
 scan(0,[],0,1);
 const memo=new Map();
 function win(c,m,h){
  if(c.filter(x=>x>=0).length<=1)return true;if(!h)return false;
  const key=[...c,...m,h].join();if(memo.has(key))return memo.get(key);
  for(let j=0;j<m.length;j++)if(m[j]){
   const q=B[j][0],n=m.slice();n[j]--;
   const answers=[...new Set(q.filter((_,i)=>c[i]>=0)),"other"];
   if(answers.every(v=>win(c.map((x,i)=>Math.max(-1,x-(v!==q[i]))),n,h-1))){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 const want=k?4:5;
 if(best[2]!==want||ways[2]!==[80640,1088,1088,1156][k]||
    !win([1,1,1,1],B.map(a=>a[1]),want)||win([1,1,1,1],B.map(a=>a[1]),want-1))throw Error("one-fault optimum");
 for(let d=1;d<=23;d++)if(best[d-1]!==(d>(k===3?21:20)?Infinity:d<(k?7:8)?Math.ceil((k?4/3:3/2)*d-1e-10):2*d-4))throw Error("frontier "+[k,d]);
 console.log([k,[...T],best,ways[2]]);
}

```

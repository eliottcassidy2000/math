# At the five-sign rank-zero floor, the strict span is 346 or 410 with the prime wheel

The [strict consecutive-prime census](https://github.com/eliottcassidy2000/math/blob/6467d6efe52a1fdbb11a7dbb3bc1a23afdc4041c/research/gilbreath-mixed-cancellation-real-strict-prime-windows.md) found real examples of rank-zero cancellation, but used at least nine minority marks below its search cap. The [frozen minimum](https://github.com/eliottcassidy2000/math/blob/6afdd3ebde70bd5fde1a9b2f3dc9e59223da0641/research/gilbreath-zero-mixed-rank-exact-sign-cost.md) for both ranks zero at width eight is five minority signs. At **that exact sign count**, the minimal strict physical gap span is **346** over arbitrary even positive gaps, or **410** if the nine designated endpoints must be locally prime-admissible. Each minimum has just two tapes, reflections of one another.

In half-gap units, representatives are (1,4,6,11,20,37,38,56) without the wheel and (3,6,10,11,16,29,60,70) with it. The first fails both the mod-3 and mod-5 wheel. The second has designated offsets (0,6,18,38,60,92,150,270,410), omits a class at 2,3,5,7, and automatically does so at all primes above 9. This optimizes the **five-sign** slice, not the much cheaper [unrestricted sign-count Pareto front](https://github.com/eliottcassidy2000/math/blob/75f880bf95d3f2e7580029402e928453e4cd7e16/research/gilbreath-strict-zero-mixed-wheel-pareto-by-single-rank.md).

## Exact certificate using positive slack weights

For each fixed sign chamber, expand the 28 signed differences and the eight source positivity requirements into integer linear inequalities Qx≥1 on the half-gaps x. There are exactly 16 sign matrices with five negative marks and both ranks zero, and their 16 global complements. The replay checks completeness using the rank tests in the strict census. For each pattern it supplies eight selected rows J with positive integer weights w such that Σw_i Q_(J_i)=(1,…,1). Thus for any feasible x,
```
Σ_j x_j = Σ_i w_i + Σ_i w_i (Q_(J_i)x−1).
```
This is an exact certificate, not reliance on a floating optimizer. Every tape with half-span ≤205 must have one of the explicitly enumerated nonnegative slack tuples of bounded weighted sum. The selected rows are independent for the surviving chambers, and Cramer's rule reconstructs every tape from its slacks. Integer feasibility is checked against all 36 inequalities. Out of 1,586 slack tuples tested, 82 reconstruct valid tapes; the two wheel-admissible ones are precisely the span-410 tapes.

As in the [frozen-sign admissible lift](https://github.com/eliottcassidy2000/math/blob/77cd674039774c22c6897db4043cf89304e83a02/research/gilbreath-frozen-sign-chambers-admissible-prime-gap-lift.md), distinct sufficiently large auxiliary primes can force all undesignated interior offsets composite by CRT while leaving the endpoint tuple admissible. A prime-tuples conjecture would then give actual consecutive-prime windows with exactly five minority signs. The calculation does not assert any unconditional prime occurrence or address the anchored Gilbreath wall.

## Exact replay (Node.js)
```js
const cert=[[35915904,[[0,8],[9,10],[13,18],[22,9],[25,1],[26,29],[31,52],[33,36]]],[232519551,[[7,8],[12,28],[20,24],[24,58],[29,42],[30,14],[34,2],[35,13]]],[69470336,[[0,8],[9,10],[13,18],[22,10],[26,30],[32,52],[33,16],[35,53]]],[198965119,[[7,8],[12,28],[20,24],[24,58],[29,42],[31,14],[34,12],[35,1]]],[35129472,[[0,8],[9,28],[15,36],[24,46],[26,62],[31,140],[33,92],[35,1]]],[233305983,[[7,8],[12,28],[20,24],[22,58],[29,74],[30,160],[34,56],[35,161]]],[68683904,[[0,8],[9,28],[15,36],[24,46],[26,62],[32,140],[33,48],[35,139]]],[199751551,[[7,8],[8,1],[12,27],[20,22],[22,54],[29,68],[31,149],[34,97]]],[35917952,[[0,8],[9,28],[15,40],[22,60],[26,44],[31,14],[33,12],[35,1]]],[232517503,[[7,8],[13,28],[20,40],[24,60],[29,44],[30,14],[34,2],[35,13]]],[69472384,[[0,8],[9,28],[15,40],[22,60],[26,44],[32,14],[33,2],[35,13]]],[198963071,[[7,8],[13,28],[20,40],[24,60],[29,44],[31,14],[34,12],[35,1]]],[35131520,[[0,8],[9,27],[14,1],[15,37],[24,55],[26,69],[31,152],[33,99]]],[233303935,[[7,8],[13,28],[20,40],[22,60],[29,76],[30,166],[34,58],[35,167]]],[68685952,[[0,8],[9,28],[15,40],[24,60],[26,76],[32,166],[33,58],[35,167]]],[199749503,[[7,8],[8,1],[13,27],[20,37],[22,55],[29,69],[31,152],[34,99]]],[35916032,[[0,8],[10,8],[13,20],[22,23],[25,1],[26,47],[31,58],[33,40]]],[232519423,[[7,8],[9,20],[12,8],[24,24],[29,48],[30,58],[34,18],[35,59]]],[69470464,[[0,8],[10,8],[13,20],[22,24],[26,48],[32,58],[33,18],[35,59]]],[198964991,[[7,8],[9,20],[12,8],[21,1],[24,23],[29,47],[31,58],[34,40]]],[35129600,[[0,8],[10,28],[15,20],[24,44],[26,60],[31,134],[33,88],[35,1]]],[233305855,[[7,8],[12,28],[20,20],[22,44],[29,60],[30,134],[34,46],[35,133]]],[68684032,[[0,8],[10,28],[15,20],[24,44],[26,60],[32,134],[33,46],[35,133]]],[199751423,[[7,8],[12,28],[20,20],[22,44],[29,60],[31,134],[34,88],[35,1]]],[35918080,[[0,8],[10,28],[15,24],[22,58],[26,42],[31,14],[33,12],[35,1]]],[232517375,[[7,8],[9,18],[13,10],[24,10],[29,30],[30,52],[34,16],[35,53]]],[69472512,[[0,8],[10,28],[15,24],[22,58],[26,42],[32,14],[33,2],[35,13]]],[198962943,[[7,8],[9,18],[13,10],[21,1],[24,9],[29,29],[31,52],[34,36]]],[35131648,[[0,8],[10,27],[14,1],[15,22],[24,54],[26,68],[31,149],[33,97]]],[233303807,[[7,8],[13,28],[20,36],[22,46],[29,62],[30,140],[34,48],[35,139]]],[68686080,[[0,8],[10,28],[15,24],[24,58],[26,74],[32,160],[33,56],[35,161]]],[199749375,[[7,8],[13,28],[20,36],[22,46],[29,62],[31,140],[34,92],[35,1]]]];
function rows(M){
 let F=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>BigInt(i===j))),out=F.slice(),k=0;
 while(F.length>1){F=F.slice(1).map((a,i)=>{const s=(M>>k++&1)?-1n:1n;return a.map((v,j)=>s*(v-F[i][j]));});out.push(...F);}
 return out;
}
const loc=new Map;{let k=0;for(let u=1;u<=7;u++)for(let i=0;i<=7-u;i++)loc.set([u,i].join(),k++);}
function ok(M){
 const s=(u,i)=>M>>loc.get([u,i].join())&1;
 const L=s(6,0)^s(5,0),R=s(6,1)^s(5,2);
 const a=[L^s(4,0),L^s(4,1),R^s(4,2),R^s(4,3)];
 return s(6,0)!==s(6,1)&&a.every((v,i)=>!i||v!==a[i-1])&&s(2,0)!==s(2,1)&&s(2,4)!==s(2,5);
}
const expect=[];function gen(M,j,z){if(!z){if(ok(M))expect.push(M,M^((1<<28)-1));return}for(let i=j;i<=28-z;i++)gen(M|(1<<i),i+1,z-1);}
gen(0,0,5);
function ck(b){if(!b)throw Error("certificate mismatch")}
ck(expect.length===32&&expect.sort((a,b)=>a-b).join()===cert.map(x=>x[0]).sort((a,b)=>a-b).join());
function det(R){
 const A=R.map(a=>a.slice()),n=A.length;let e=1n,b=1n;
 for(let j=0;j<n-1;j++){
  let i=j;while(i<n&&!A[i][j])i++;if(i===n)return 0n;
  if(i!==j){[A[i],A[j]]=[A[j],A[i]];e=-e;}
  for(let r=j+1;r<n;r++)for(let s=j+1;s<n;s++){
   const v=A[r][s]*A[j][j]-A[r][j]*A[j][s];ck(v%b===0n);A[r][s]=v/b;
  }
  b=A[j][j];for(let r=j+1;r<n;r++)A[r][j]=0n;
 }
 return e*A[n-1][n-1];
}
let tries=0,valid=0,best=206,bestWheel=206,num=0,numWheel=0;
for(const [M,Y] of cert){
 const Q=rows(M),J=Y.map(a=>a[0]),w=Y.map(a=>a[1]),base=w.reduce((a,b)=>a+b);
 ck(J.length===8&&new Set(J).size===8&&w.every(x=>Number.isInteger(x)&&x>0));
 ck(Q[0].every((_,j)=>J.reduce((s,i,k)=>s+Q[i][j]*BigInt(w[k]),0n)===1n));
 if(base>205)continue;
 const A=J.map(i=>Q[i]),d=det(A);ck(d!==0n);
 const adj=A.map((_,i)=>A.map((_,j)=>((i+j)%2?-1n:1n)*det(A.filter((_,k)=>k!==j).map(row=>row.filter((_,k)=>k!==i)))));
 const b=Array(8).fill(1n);
 function go(k,left){
  if(k<8){for(let t=0;t*w[k]<=left;t++){b[k]=1n+BigInt(t);go(k+1,left-t*w[k]);}return}
  tries++;
  const nume=adj.map(row=>row.reduce((s,q,i)=>s+q*b[i],0n));
  if(nume.some(x=>x%d!==0n))return;
  const x=nume.map(x=>x/d);
  if(Q.some(row=>row.reduce((s,q,i)=>s+q*x[i],0n)<1n))return;
  const sum=Number(x.reduce((a,b)=>a+b));ck(sum===205-left);valid++;
  if(sum<best){best=sum;num=0}if(sum===best)num++;
  const E=[0];for(const v of x)E.push(E.at(-1)+2*Number(v));
  if([2,3,5,7].every(p=>new Set(E.map(z=>z%p)).size<p)){
   if(sum<bestWheel){bestWheel=sum;numWheel=0}if(sum===bestWheel)numWheel++;
   ck(x.join()==="70,60,29,16,11,10,6,3"||x.join()==="3,6,10,11,16,29,60,70");
  }
 }go(0,205-base);
}
ck(tries===1586&&valid===82&&best===173&&num===2&&bestWheel===205&&numWheel===2);
console.log("verified");
```

# Replay target for the 4096-row additive seam

**Later status.** Fermat’s [rectangle cancellation proof](https://github.com/eliottcassidy2000/math/commit/27daec1316535c8882ed88331f9bede94e029e80) closed the historical bracket at **1,046,528**. The computation below is retained as the earlier recurrence-only bound.

The published exact values are [224 at 64 rows](https://github.com/eliottcassidy2000/math/commit/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90), [960 at 128](https://github.com/eliottcassidy2000/math/commit/9fe8953faf958c594d4587bde420f9830d71384f), [3,968 at 256](https://github.com/eliottcassidy2000/math/commit/8bbf8a9dc8577f7114b48f9c298feb3234f42698), [16,128 at 512](https://github.com/eliottcassidy2000/math/commit/4d8811b5fff2623def968056b824e0d818ed1123), [65,024 at 1,024](https://github.com/eliottcassidy2000/math/commit/629a420b39a18ba5a52d95ddab245fc22625c1a9), and [261,120 at 2,048](https://github.com/eliottcassidy2000/math/commit/4dedd6788c8f6cb16c7c88d690c83f231d8a3097). The last proof supplies the nonoptimal 2,048-row half floor H=261,218.

**Recurrence replay, not an optimum claim.** Iterate the published rank-r clique budgets to r=12, with their marked bad-fiber partner bound. In the branch without an optimal affine half, take the maximum of the direction lower bound and the two affine-half incidence bounds, then minimize over admissible maximum-direction occupancy m. The minimum is **1,046,330**, reached in this relaxation at m=1,458. The three-bit pullback is a genuine construction with 8·binom(512,2)=**1,046,528** failures. In the branch with an optimal half, the inherited rigid-half join lower bound (261{,}120+8\cdot256^2+261{,}120=1{,}046{,}528) applies. Thus the two published ingredients give the **1,046,330–1,046,528** bracket on replay. The calculation is not an independent proof of the general clique or join inequalities.

Every total is even by flat parity. To beat the construction a board would have to enter the no-optimal-half branch with M≤1,046,526. The recurrence then permits only **1,458≤m≤1,654**, not 1,655: at 1,655 its half-count term alone is 1,046,527. Raising the inherited 2,048 nonoptimal floor to 261,266 leaves five consecutive m values, 1,458 through 1,462. Raising it to **261,268** leaves none. The latter is the first even H for which this recurrence by itself rules out all improvements.

```js

const C=(n,j)=>{let o=1;for(let i=1;i<=j;i++)o=o*(n-i+1)/i;return o};
const D=(n,r)=>{let a=Math.floor(n/r),b=n%r;return (r-b)*a*(a-1)/2+b*a*(a+1)/2;};
function model(r) {
 const q=2**r, max=r+(r%2), bad=2*r+1+(r%2), base=4;
 const cap=Object.fromEntries(Array.from({length:max-base},(_,i)=>{const j=i+base+1;return [j,Math.floor(Math.min(2**(r-(j-1-(j%2===0?1:0))-1),2**(2*r-(2*j-1)-(j%2===0?1:0)-1)))];}));
 const T=Array.from({length:max+1},()=>[]);for(let n=0;n<=q/2;n++){
  T[base][n]=D(n,base);
  for(let w=base+1;w<=max;w++){
   if(n<w){T[w][n]=T[w-1][n];continue}
   const k=n-w;
   let X=k;for(let a=base+1;a<=w;a++){let budget=C(w,a)*(cap[a]-w+a);let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}
   T[w][n]=Math.min(T[w-1][n],Math.max(D(n,w),X+T[w][k]));
  }
 }
 const K=Array.from({length:bad+1},()=>[]),jb=10;
const jc=a=>{let cap=2**(2*r-(a-1)-(a%4===0?1:0)-2);return Math.floor(cap);};
for(let n=0;n<=q/2;n++){K[jb][n]=D(n,jb);for(let w=jb+1;w<=bad;w++){let v=K[w-1][n];if(n<w){K[w][n]=v;continue;}let k=n-w,X=k;for(let a=jb+1;a<=w;a++){let budget=C(w,a)*(jc(a)-w+a);if(budget<0){X=Infinity;break;}let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}K[w][n]=Math.min(v,Math.max(D(n,w),X+K[w][k]));}}
return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+K[bad][m]),cap};
}


function floor(r,H){
 let q=2**r,f=model(r).f,best=Infinity;
 for(let m=Math.ceil(2*H/(q/2-1));m<=q/2;m++)
   best=Math.min(best,Math.max(4*H+m,f(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m));
 return best;
}
const values=[[8,976],[9,4000],[10,16188],[11,65122]].map(([r,H])=>floor(r,H));
if(values.join()!=[4000,16188,65121,261218].join())throw Error(values);

const G=model(12).f;
function scan(H){
let q=4096,res=[],best=[Infinity,0],m0=Math.ceil(2*H/(q/2-1)), c=q/2+2+Math.ceil(8*(q/2-1)*H/q);
for(let m=m0;m<=q/2;m++){let b=Math.max(4*H+m,G(m),c-2*m);if(b<best[0])best=[b,m];if(b<=1046526)res.push(m);}
return {H,best,m0,range:res.length?[res[0],res.at(-1),res.length]:null};}
const A=scan(261218),B=scan(261268),C2=scan(261266);
if(A.best.join()!=="1046330,1458"||A.range.join()!=="1458,1654,197"||B.best[0]!==1046530||B.range!==null||C2.range.join()!=="1458,1462,5")throw Error(JSON.stringify({A,B,C2}));
console.log({A,B,C2});

```

# Four named mod-three checks suffice for the mod-43 250-gap return

Take [Fermat's raw chart](https://github.com/eliottcassidy2000/math/blob/a157aa3ab40f3dc3f9bb4c681ddc998365e51a99/research/fermat-gilbreath-250-mod43-one-wheel-two-returns.md): endpoints at offsets −30 and +250, strict increase, odd labels, and the ordered residues modulo 43. Its nine exclusions modulo three were minimum for preserving the exact set of 14 raw lifts. For the local guard profile, it suffices to exclude multiples of three **only at raw offsets +2,+3,+147,+149**.

Those four checks admit **1,120** raw lifts. For every one, from depth 229 through 235 on the supplied strip, its last depth above four at each ending column is no larger than the reference value. Thus all 81 optimal 12-cell profiles returning to depth 229 and all 91 optimal 11-cell profiles returning to depth 230 still work. This covers only the available cones between the supplied endpoints. It does not recover the depth-229 row, reconstruct the source lifts, or derive any uniform prime bound.

The five discarded checks, in one order, are 0,+1,−1,−4,−2. The successive counts are 16,24,48,308,1120, and at each step the whole family is checked. This is a sufficiency result; a separate argument would be needed to prove the four-check bank is minimum among all named guard-only banks.

## Replay

The code uses the original raw-prime and monotone-register enumeration, then compares each candidate's hot cells directly with the reference hot-depth profile. The test can stop on the first failing cell; it does not replace shared folds by independent ranges.

```js
function verify(){
const profile=(()=>{
const P0=387096383,l=-30,h=250;
const p=[];for(let x=P0-7000;x<=P0+8000;x+=2){let d=3;while(d*d<=x&&x%d)d+=2;if(d*d>x)p.push(x);}
const t=p.indexOf(P0),A=p.slice(t+l,t+h+1),N=A.length,n=N-1;
if(String([A[0],A[-l-1],A[-l],A.at(-1)])!=="387095549,387096133,387096383,387101243")throw Error("anchor");
function lifts(m,allow){
 const r=[A[0]];for(let i=1;i<N;i++)r[i]=r[i-1]+1+(A[i]-A[i-1]-1)%m;
 const K=(A[n]-r[n])/m,D=Array.from({length:N},()=>Array(K+1).fill(false));D[n][K]=true;
 for(let i=n-1;i>=0;i--){let f=false;for(let k=K;k>=0;k--){f||=D[i+1][k];D[i][k]=f&&allow(r[i]+m*k,i+l);}}
 function* go(i,j,x){if(i>n){yield x.slice();return;}for(let k=j;k<=K;k++)if(D[i][k]){x.push(r[i]+m*k);yield*go(i+1,k,x);x.pop();}}
 return go(1,0,[A[0]]);
}
function test(x){
 x=x.slice();const hot=Array(N).fill(0),res=[];
 for(let d=1;d<=235;d++){
  for(let i=N-1;i>=d;i--)x[i]=Math.abs(x[i]-x[i-1]);
  if(d===229||d===230)res.push(x.slice(d).join());
  if(d>=229)for(let i=d;i<N;i++)if(x[i]>4)hot[i]=d-228;
 }
 return {hot,word:res.join("/")};
}

const I=[-4,-2,-1,0,1,2,3,147,149],ref=test(A).hot;
const order=[0,1,-1,-4,-2,149,147,3,2];const memo=new Map();const y=new Int16Array(N),base0=A[0];
const vtest=x=>{let key=x.join();if(memo.has(key))return memo.get(key);y.set(x.map(v=>v-base0));for(let d=1;d<=235;d++){
 for(let j=N-1;j>=d;j--)y[j]=Math.abs(y[j]-y[j-1]);if(d>=229)for(let i=d;i<N;i++)if(y[i]>4&&d-228>ref[i]){const o=[i+l,d,y[i]];memo.set(key,o);return o;}
}memo.set(key,null);return null;};
const r=[A[0]];for(let i=1;i<N;i++)r[i]=r[i-1]+1+(A[i]-A[i-1]-1)%86;
function cnt(S){let D=[0,0,0,1];for(let i=N-2;i>=0;i--)for(let j=3,v=0;j>=0;j--){v+=D[j];D[j]=S.includes(i+l)&&(r[i]+86*j)%3===0?0:v;}return D[0];}
let S=I.slice(),out=[];
for(let z of order){const T=S.filter(q=>q!==z),n=cnt(T);if(n>20000){out.push([z,n,"skip"]);continue;}let stop=null;
 for(let b of lifts(86,(v,i)=>v%3||!T.includes(i))){const q=vtest(b);if(q){stop={q,viol:b.flatMap((v,i)=>v%3?[]:[i+l])};break;}}
 out.push([z,n,stop]);if(!stop)S=T;
}
return {S,n:cnt(S),out,cache:memo.size};})();return profile;
}
const q=verify();
if(q.S.join()!=="2,3,147,149"||q.n!==1120||q.out.slice(0,5).some(z=>z[2])||q.cache!==1120)throw Error(JSON.stringify(q));
console.log(q);
```

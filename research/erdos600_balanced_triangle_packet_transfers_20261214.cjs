// Replay of the paired triangle transfer proof.
function edgeCount(a,w){let s=0; for(let i=0;i<w.length;i++)for(let j=0;j<i;j++)if(a[i][j])s+=w[i]*w[j];return s;}
function check(a,w,pairs,b){
 const base=edgeCount(a,w);let total=0,max=-Infinity;
 for(let mask=0;mask<2**pairs.length;mask++){
  const y=w.slice();
  pairs.forEach(([A,B],i)=>{const s=(mask>>i&1)?1:-1;for(const u of A)y[u]+=s;for(const v of B)y[v]-=s;});
  if(y.reduce((s,t)=>s+t,0)!==w.reduce((s,t)=>s+t,0))throw Error("vertex count");
  for(let i=0;i<y.length;i++)for(let j=0;j<i;j++)if(a[i][j]){
    let p=0;for(let k=0;k<y.length;k++)if(a[i][k]&&a[j][k])p+=y[k];
    if(p<1||p>b+1)throw Error("page cap");
  }
  const d=edgeCount(a,y)-base; total+=d;max=Math.max(max,d);
 }
 let predicted=0;
 for(const [A,B] of pairs)predicted+=6-A.reduce((s,i)=>s+B.filter(j=>a[i][j]).length,0);
 if(total!==2**pairs.length*predicted||max<3*pairs.length)throw Error("gain");
 return {predicted,max};
}
let tested=0;
for(let mask=0;mask<(1<<9);mask++){
 const a=Array.from({length:9},()=>Array(9).fill(0));
 const e=(i,j)=>a[i][j]=a[j][i]=1;
 for(const g of [0,3])for(let i=g;i<g+3;i++)for(let j=g;j<i;j++)e(i,j);
 let X=[],Y=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(mask>>>(3*i+j)&1){X.push(i);Y.push(j);}
 if(new Set(X).size!==X.length||new Set(Y).size!==Y.length)continue;
 X.forEach((i,k)=>{const j=Y[k]+3;e(i,j);e(i,6+k);e(j,6+k);});
 for(let wmask=0;wmask<(1<<9);wmask++){
  const w=Array.from({length:9},(_,i)=>2+(wmask>>>i&1));
  check(a,w,[[[0,1,2],[3,4,5]]],3);
  tested++;
 }
}
// Four internal triangles; cross edges connect the positive-side triangles of two pairs.
const a=Array.from({length:15},()=>Array(15).fill(0));
const e=(i,j)=>a[i][j]=a[j][i]=1;
for(const g of [0,3,6,9])for(let i=g;i<g+3;i++)for(let j=g;j<i;j++)e(i,j);
for(let i=0;i<3;i++){e(i,6+i);e(i,12+i);e(6+i,12+i);}
const mixed=check(a,Array(15).fill(2),[[[0,1,2],[3,4,5]],[[6,7,8],[9,10,11]]],2);
console.log(JSON.stringify({tested,mixed}));
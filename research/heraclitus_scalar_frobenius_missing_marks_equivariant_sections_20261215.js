const submasks=n=>Array.from({length:1<<n},(_,m)=>Array.from({length:n},(_,i)=>i).filter(i=>m>>i&1));
function brute(S,mm){
 const n=mm[0].length,inS=new Set(S),r=Array(n).fill(-1);
 for(const s of S)r[s]=s;
 const m=mm.flatMap(row=>row.map((y,x)=>[row,x,y]));
 function dfs(k){if(m.some(([row,x,y])=>r[x]>=0&&r[y]>=0&&row[r[x]]!==r[y]))return false;if(k===n)return true;if(inS.has(k))return dfs(k+1);for(const a of S){r[k]=a;if(dfs(k+1))return true}r[k]=-1;return false}
 return dfs(0);
}
let forestChecks=0, ferrersChecks=0, diamond=false;
function heights(pp,restrict=null){const h=Array(pp.length).fill(0);for(let i=pp.length-1;i>=0;i--)if(pp[i]!==i&&(!restrict||restrict.has(i)))h[pp[i]]=Math.max(h[pp[i]],1+h[i]);return h}
function trees(pp,n){
 if(pp.length===n){const h=heights(pp);for(const S of submasks(n)){if(!S.length||S.some(i=>!S.includes(pp[i])))continue;const hh=heights(pp,new Set(S));const want=S.every(i=>pp[i]===i||h[i]===hh[i]);if(want!==brute(S,[pp]))throw Error("forest check");forestChecks++}return}
 for(let i=0;i<=pp.length;i++)trees([...pp,i],n);
}
for(let n=1;n<=6;n++)trees([],n);
const F=Array.from({length:9},(_,i)=>[i%3,Math.floor(i/3)]);
for(const X of submasks(F.length)){
 if(!X.length||X.some(i=>F.some(([a,b],j)=>a<=F[i][0]&&b<=F[i][1]&&!X.includes(j))))continue;
 const mm=[0,1].map(d=>X.map(i=>{const v=F[i].slice();v[d]=Math.max(v[d]-1,0);return X.findIndex(j=>F[j][0]===v[0]&&F[j][1]===v[1])}));
 for(const S of submasks(X.length)){if(!S.length||S.some(i=>mm.some(v=>!S.includes(v[i]))))continue;
 const J=[0,1].map(d=>S.some(i=>F[X[i]][d]>0)), want=X.every((x,i)=>S.includes(i)===F[x].every((v,d)=>J[d]||!v));
 if(want!==brute(S,mm))throw Error("Ferrers check");ferrersChecks++;
 if(X.join(",")==="0,1,3,4"&&S.join(",")==="0,1,2")diamond=!want;
 }
}
if(!diamond)throw Error("diamond check");console.log({forestChecks,ferrersChecks,diamond});

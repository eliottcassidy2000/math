"use strict";

function paths(n,x,pin=0) {
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)pairs.push([i,j]);
 const A=Array.from({length:n},()=>Array(n).fill(false));
 for(let i=0;i<n-1;i++)A[i][i+1]=true;
 for(let k=0;k<pairs.length;k++){const [i,j]=pairs[k];if(x&(1<<k))A[j][i]=true;else A[i][j]=true;}
 const p=[],ans=new Set();
 const dfs=used=>{
   if(p.length===n){if((pin&2)&&p[n-1]!==n-1)return;let y=0;for(let k=0;k<pairs.length;k++){const [i,j]=pairs[k];if(A[p[j]][p[i]])y|=1<<k;}ans.add(y);return;}
   for(let v=0;v<n;v++)if(!(used&(1<<v))&&(p.length?A[p.at(-1)][v]:(!(pin&1)||v===0))){p.push(v);dfs(used|(1<<v));p.pop();}
 };dfs(0);return ans;
}

function axis(n,x){
 const p=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)p.push([i,j]);
 let y=0;for(let k=0;k<p.length;k++){const [i,j]=p[k];if(x&(1<<k))y|=1<<p.findIndex(([a,b])=>a===n-1-j&&b===n-1-i);}
 return y;
}
const check=(x,msg)=>{if(!x)throw Error(msg)};
function same(l,r){return l.slice().sort((a,b)=>a-b).join()===r.slice().sort((a,b)=>a-b).join()}
function maskList(n,t,u,pin){
 const full=(1<<((n-1)*(n-2)/2))-1,S=paths(n,t);
 return [...paths(n,u,pin)].map(x=>x^full).filter(x=>S.has(x));
}
function block(n,t,u,v,A,B,pins,outer=false){
 check(axis(n,u)===v,"reflection");
 for(const p of pins){
   check(same(A,maskList(n,t,u,p)),`first sign at width ${n}, pin ${p}`);
   check(same(B,maskList(n,t,v,p)),`second sign at width ${n}, pin ${p}`);
 }
 if(outer)for(const x of [t,u])check(!paths(n,x).has(axis(n,x)),`nonself converse width ${n}, mask ${x}`);
}
block(8,25784,75056,9648,[681118,1496151],[1633947,1664783,1973853],[0,1,2,3],true);
block(6,92,42,296,[963,981],[455],[3]);
block(7,1336,188,6544,[28581,31683],[14511],[3]);
block(8,22068,25380,140072,[1744411,1891863,1956951],[970255,2017886,2018063],[0,1,2,3],true);
block(7,948,1448,4552,[25559,14717],[28253,19735],[0,1,2,3],true);
for(let n=1;n<=8;n++){
 const U=(1<<((n-1)*(n-2)/2))-1;
 block(n,0,U,U,[0],[0],[3]);
}
console.log("Verified rooted templates, both central parities, and nonself-converse outer blocks.");

block(4,0,7,7,[0],[0],[3]);
block(4,1,6,3,[1],[],[3]);
block(4,2,1,4,[6],[3],[3]);
block(6,92,84,196,[491,747],[],[3]);
block(7,1336,2458,8604,[10405,22730],[],[3]);
const profiles=new Set();
for(let t=0;t<8;t++)for(let u=0;u<8;u++)
 profiles.add([maskList(4,t,u,3).length,maskList(4,t,axis(4,u),3).length].join(","));
check([...profiles].sort().join("|")==="0,0|0,1|1,0|1,1","four-vertex truth table");
for(let n=1;n<=3;n++)for(let m=0;m<(1<<((n-1)*(n-2)/2));m++)
 check(axis(n,m)===m,"smaller cores cannot distinguish reflected targets");
check(paths(4,2).size===5,"five-tiling class");
for(let r=1;r<=25;r++){
 let a=2n**BigInt(2*r+1),b=3n**BigInt(2*r);
 check((a+b)%9n===a%9n&&((a-b)%9n+9n)%9n===a%9n,"decimal checksum");
 check(b%(3n**BigInt(2*r+1))!==0n,"first distinguishing ternary place");
}
console.log("Verified the four-vertex gate and same-source checksum twins for both central parities.");

function check(m,order){
 const n=(1<<m)-1,k=(n-1)/3,d=Array.from({length:m},(_,i)=>1<<i),holes=[],E=Array.from({length:m},()=>new Int32Array(n).fill(1));let s=0;
 for(let i of order){E[i][s]=0;holes[i]=s;s=(s+d[i])%n;}if(s!==0)throw Error();
 function prev(F,i){let j=(i+m-1)%m;return E[i].map((_,s)=>{let x=(s+n-d[j])%n;return E[i][x]-F[x]-F[(x+d[i])%n]})}
 let F=new Int32Array(n);for(let z=0;z<m;z++)F=prev(F,(m-z)%m);
 if(F.some(x=>x!==k&&x!==k+2))return null;F=F.map(x=>(x-k)/2);
 const T=[F];
 for(let z=0;z<m-1;z++){F=prev(F,(m-z)%m);if(F.some(x=>x!==0&&x!==1))return null;T.push(F);}
 if(F.reduce((s,x)=>s+x,0)!==k)throw Error();
 return T.reverse().map((f,i)=>Array.from(f).flatMap((x,j)=>x?[j]:[]));
}
const build=(Circles)=>{
 const ds=[1,3,5], S=[];const norm=x=>((x%31)+31)%31,sort=a=>a.slice().sort((x,y)=>x-y),edge=(a,b)=>Math.min(a,b)*31+Math.max(a,b);
 for(let i=0;i<3;i++){
  let x=Circles[i],a=ds[i],g=[...Array(31).keys()].find(j=>j*a%31===1),orders=x.map((p,j)=>Math.log2(norm((x[(j+1)%5]-p)*g))),h=orders.indexOf(0);
  let F=check(5,[...orders.slice(h),...orders.slice(0,h)]);F.unshift(F.pop());
  for(let l=0;l<5;l++)for(let s of F[l]){let c=norm(a*s+x[h]),d=a*(1<<l)%31;S.push(sort([norm(c-d),c,norm(c+d)]));}
 }
 let L=new Set(Circles.flatMap(C=>C.map((v,j)=>edge(v,C[(j+1)%5]))));
 while(L.size){let z=[...L][0],a=Math.floor(z/31),b=z%31,c=[...Array(31).keys()].find(v=>v!==a&&v!==b&&L.has(edge(a,v))&&L.has(edge(b,v)));if(c===undefined)return;S.push(sort([a,b,c]));L.delete(z);L.delete(edge(a,c));L.delete(edge(b,c));}
 return S;
};
const C=[[0,1,3,7,15],[0,3,15,21,7],[16,21,0,18,7]], old=[[0,1,3],[0,18,7],[15,1,18],[15,3,7]], insert=[[0,1,18],[0,3,7],[15,1,3],[15,18,7]];
const starters=[[[0,1,3],[0,4,11],[0,5,15],[0,6,18],[0,8,17]],[[0,1,8],[0,2,11],[0,3,16],[0,4,10],[0,5,17]],[[0,1,5],[0,2,9],[0,3,15],[0,6,17],[0,8,18]],[[0,1,15],[0,2,6],[0,3,8],[0,7,18],[0,9,19]],[[0,1,17],[0,2,24],[0,3,13],[0,4,12],[0,5,11]],[[0,1,10],[0,2,16],[0,3,26],[0,4,24],[0,6,19]],[[0,1,13],[0,2,7],[0,3,11],[0,4,14],[0,6,15]],[[0,1,6],[0,2,13],[0,3,12],[0,4,21],[0,7,15]],[[0,1,19],[0,2,8],[0,3,10],[0,4,15],[0,5,14]],[[0,1,22],[0,2,5],[0,4,16],[0,6,14],[0,7,20]],[[0,1,11],[0,2,28],[0,4,19],[0,6,13],[0,8,22]],[[0,1,21],[0,2,26],[0,3,19],[0,4,13],[0,6,23]],[[0,1,12],[0,2,25],[0,3,18],[0,4,9],[0,7,17]],[[0,1,27],[0,2,15],[0,3,9],[0,7,21],[0,8,19]],[[0,1,7],[0,2,17],[0,3,21],[0,4,26],[0,8,20]],[[0,1,25],[0,2,10],[0,3,22],[0,4,17],[0,5,16]],[[0,1,14],[0,2,23],[0,3,25],[0,4,20],[0,5,12]],[[0,1,26],[0,2,12],[0,3,14],[0,4,22],[0,7,23]],[[0,1,9],[0,2,18],[0,3,20],[0,4,25],[0,5,24]],[[0,1,4],[0,2,21],[0,5,13],[0,6,20],[0,7,16]],[[0,1,23],[0,2,20],[0,3,27],[0,5,19],[0,6,21]],[[0,1,28],[0,2,19],[0,5,25],[0,7,22],[0,8,21]]];
const sort=t=>t.slice().sort((a,b)=>a-b), key=t=>sort(t).join(",");
const victims=new Set(old.map(key)), B=build(C);
if(!B||!old.every(v=>B.some(t=>key(t)===key(v))))throw Error("illegal trade");
const S=B.filter(t=>!victims.has(key(t))).concat(insert), used=new Set();
const ap=t=>new Set([[0,1],[0,2],[1,2]].map(([a,b])=>{const d=Math.abs(t[a]-t[b]);return Math.min(d,31-d)})).size<3;
function certify(T) {
 const edges=new Set();
 for(const t of T) {
  const [a,b,c]=sort(t), k=key(t);
  if(used.has(k))throw Error("triangle overlap");
  used.add(k);
  for(const h of [31*a+b,31*a+c,31*b+c]){
   if(edges.has(h))throw Error("pair repeat");edges.add(h);
  }
 }
 if(T.length!==155||edges.size!==465)throw Error("not a Steiner sheet");
}
certify(S);if(S.filter(ap).length!==149)throw Error("progression count");
for(const row of starters)certify(row.flatMap(t=>Array.from({length:31},(_,i)=>t.map(x=>(x+i)%31))));
if(used.size!==3565)throw Error("global packing size");

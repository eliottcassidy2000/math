// node witt_single_ray_interval_replay.js
const mod=(x,m)=>(x%m+m)%m;
function merge(a){
 a.sort((x,y)=>x[0]-y[0]||x[1]-y[1]);
 const b=[];
 for(const [l,u] of a){const e=b.at(-1);if(e&&l<=e[1]+1)e[1]=Math.max(e[1],u);else b.push([l,u]);}
 return b;
}
function arc(l,u,m){
 if(l>u)return [];
 if(u-l+1>=m)return [[0,m-1]];
 const p=mod(l,m), q=p+u-l;
 return q<m?[[p,q]]:[[0,q-m],[p,m-1]];
}
function intersect(a,b){
 const out=[];let i=0,j=0;
 while(i<a.length&&j<b.length){
 const l=Math.max(a[i][0],b[j][0]),u=Math.min(a[i][1],b[j][1]);
 if(l<=u)out.push([l,u]);
 if(a[i][1]<b[j][1])i++;else j++;
 } return merge(out);
}
function solve(q,M,marks){
 let suffix=null;
 for(let i=marks.length-1;i>=0;i--){
 const [e,r,L,U]=marks[i],m=q**(e+1);
 let a=M,b=m,u=1,v=0;
 while(b){const h=Math.floor(a/b);[a,b]=[b,a-h*b];[u,v]=[v,u-h*v];}
 if(a!==1)throw Error("not coprime");
 const inv=mod(u,m);
 const lo=Math.ceil((L-r)/M),hi=Math.floor((U-r)/M);
 const A=arc(r*inv+lo,r*inv+hi,m);
 suffix=suffix?intersect(A,merge(suffix.flatMap(([l,u])=>arc(l,u,m)))):A;
 const circular=suffix.length-(suffix.length>=2&&suffix[0][0]===0&&suffix.at(-1)[1]===m-1?1:0);
 if(circular>marks.length-i)throw Error("component estimate");
 }
 return !!suffix?.length;
}
function brute(q,M,marks,i=0,prev=0){
 if(i===marks.length)return true;
 const [e,r,L,U]=marks[i];
 for(let x=L;x<=U;x++)if(mod(x-r,M)===0&&(!i||mod(x-prev,q**(marks[i-1][0]+1))===0)&&brute(q,M,marks,i+1,x))return true;
 return false;
}
let checks=0;
const witness=B=>[[0,3,-B,B],[1,2,-B,B],[2,4,-B,B]];
for(let B=0;B<=25;B++) if(solve(3,7,witness(B))!==(B>=10))throw Error("peer example");
let rand=1;
const R=m=>((rand=(Math.imul(rand,1664525)+1013904223)>>>0)>>>8)%m;
for(const q of [2,3,5])for(const M of [1,7,11])for(let s=0;s<1900;s++){
 let e=0;const t=[];
 for(let j=0,k=1+R(4);j<k;j++){
 const lo=R(41)-25,hi=lo+R(46);
 t.push([e,R(M),lo,hi]);e+=1+R(2);
 }
 if(solve(q,M,t)!==brute(q,M,t))throw Error(JSON.stringify([q,M,t]));
 checks++;
}
console.log({checks,peerWitnessHeights:26});

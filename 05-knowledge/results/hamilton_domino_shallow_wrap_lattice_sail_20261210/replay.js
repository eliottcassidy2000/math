const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(a,n)=>((a%n)+n)%n;
function construct(q,r,w,l,k,u,v,n){
  if(k===0||n===0)return [];
  const a=k*l,b=n*v,p=k*w,s=n*u;
  const F=Array.from({length:a},(_,i)=>Math.floor(i*q/a));
  const unique=new Set(F), S=Array.from({length:q},(_,i)=>i).filter(i=>!unique.has(i));
  function pos(L,i){return L[i%L.length]+q*Math.floor(i/L.length)}
  let d=Array(q);
  F.forEach((x,i)=>d[x]=pos(F,i+p)-x-r);
  S.forEach((x,i)=>d[x]=pos(S,i+s)-x-r);
  let a0=Array.from({length:q},(_,i)=>i), dst=a0.map(i=>i+d[i]),schedule=[];
  while(dst.some((x,i)=>x!==i)){
    let m=[];
    for(let i=0;i<q;i++){let j=(i+1)%q;if(dst[i]>dst[j]+(j===0?q:0))m.push(i)}
    if(!m.length||m.some(i=>m.includes((i+1)%q)))throw Error("matching");
    for(let i of m){let j=(i+1)%q,t=j===0?q:0;[dst[i],dst[j]]=[dst[j]+t,dst[i]-t];[a0[i],a0[j]]=[a0[j],a0[i]]}
    schedule.push(m);
    if(schedule.length>q)throw Error("loop");
  }
  return schedule;
}
function replay(q,r,schedule){
  let a=Array.from({length:q},(_,i)=>i);
  for(const m of schedule)for(const i of m){let j=(i+1)%q;[a[i],a[j]]=[a[j],a[i]]}
  const P=[];a.forEach((i,j)=>P[i]=(j+r)%q);
  let seen=Array(q).fill(false),lens=[];
  for(let i=0;i<q;i++)if(!seen[i]){let l=0,j=i; do{seen[j]=true;l++;j=P[j]}while(j!==i);lens.push(l)}
  return lens.sort((a,b)=>a-b).join(',');
}
let tested=0,shallow=0;
for(let q=5;q<=42;q++)for(let r=2;r<=q/2;r++){
  let L=[];for(let w=1;w<r;w++)for(let l=1;l<q;l++)if(gcd(w,l)===1)L.push([w,l]);
  for(let [w,l] of L)for(let k=1;k*w<r&&k*l<q;k++)for(let n of [gcd(r-k*w,q-k*l)]){
    const u=(r-k*w)/n,v=(q-k*l)/n;
    if(w*v<=u*l)continue;
    const B=Math.max(Math.ceil(q*w/l)-r,r-Math.floor(q*u/v));
    if(B>=r)continue;
    const sch=construct(q,r,w,l,k,u,v,n);
    const expected=[...Array(k).fill(l),...Array(n).fill(v)].sort((a,b)=>a-b).join(',');
    if(sch.length>B||replay(q,r,sch)!==expected)throw Error(JSON.stringify({q,r,w,l,k,u,v,n,sch,B,expected}));
    tested++;if(B===1)shallow++;
  }
}
console.log(tested,shallow);
function masks(q,fn){function go(i,last,first,a){if(i===q){fn(a);return}go(i+1,false,first,a);if(!last&&!(i===q-1&&first))go(i+1,true,first||i===0,a.concat(i))}go(0,false,false,[])}
function stat(q,r,a){let p=Array.from({length:q},(_,i)=>i);for(let i of a)[p[i],p[(i+1)%q]]=[p[(i+1)%q],p[i]];let seen=[],cs=[];for(let i=0;i<q;i++)if(!seen[i]){let j=i,l=0,w=0;do{seen[j]=1;l++;const d=(p[j]-j+q+1)%q-1;w+=r+d;j=(j+r+d)%q}while(i!==j);cs.push([w/q,l])}return cs}
function choices(q,r,B){let a=[];for(let w=1;w<=r;w++)for(let l=Math.ceil(w*q/(r+B));l<=Math.floor(w*q/(r-B))&&l<=q;l++)a.push([w,l]);return a}
function bound(q,r,B){let L=choices(q,r,B),D=Array.from({length:r+1},()=>Array(q+1).fill(-Infinity));D[0][0]=0;for(let w=1;w<=r;w++)for(let l=1;l<=q;l++)for(let [a,b] of L)if(a<=w&&b<=l)D[w][l]=Math.max(D[w][l],D[w-a][l-b]+1);return D[r][q]}
let bounds=0;
for(let q=5;q<=21;q++){
  let m=Array(q).fill(0);
  masks(q,a=>{for(let r=2;r<=q/2;r++)m[r]=Math.max(m[r],stat(q,r,a).length)});
  for(let r=2;r<=q/2;r++){if(m[r]!==bound(q,r,1))throw Error("winding bound"); bounds++}
}
console.log(bounds+" exhaustive one-layer maxima");
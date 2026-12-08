"use strict";
const ck=(x,m)=>{if(!x)throw Error(m)},near=(x,y)=>Math.abs(x-y)<1e-8,R=n=>Array.from({length:n},(_,i)=>i);
const gcd=(a,b)=>b?gcd(b,a%b):a;
function mangoldt(n){
 for(let p=2;p<=n;p++)if(n%p===0){let w=n;while(w%p===0)w/=p;return w===1?Math.log(p):0;}
 return 0;
}
const d=7,q=8,X=120,units=R(q).filter(a=>gcd(a,q)===1),h=units.length;
const leg=n=>{const a=n%d;if(!a)return 0;return R(d).some(b=>b*b%d===a)?1:-1;};
const term=[];
for(let n=2;n<=X;n++)if(gcd(n,q)===1&&mangoldt(n))for(const u of units)
 term.push({n,u,v:n*u%q,w:mangoldt(n)*(1/n-1/X),e:leg(n)});
const verts=[...R(2*h).map(x=>({k:0,u:units[x%h],b:x>=h?1:0})),...term.flatMap((t,j)=>R(t.e===0?4:2).map(b=>({k:1,t,j,b:b%2,c:t.e===0?(b>>1):(b^(t.e===-1?1:0)),w:t.w/(t.e===0?2:1)}))),...R(2*h).map(x=>({k:2,v:units[x%h],c:x>=h?1:0}))];
const groups=[0,1,2].map(k=>R(verts.length).filter(i=>verts[i].k===k));
function arc(i,j){
 if(i===j)return false;let a=verts[i],b=verts[j];
 if(a.k>b.k)return !arc(j,i);
 if(a.k===b.k)return i<j;
 if(a.k===0&&b.k===1)return a.u===b.t.u&&a.b===b.b;
 if(a.k===1&&b.k===2)return a.t.v===b.v&&a.c===b.c;
 return true;
}
const read=(a,b)=>groups[1].reduce((w,t)=>w+(arc(a,t)&&arc(t,b)?verts[t].w:0),0);
const E=R(h).map(i=>R(h).map(j=>read(groups[0][i],groups[2][j])+read(groups[0][i],groups[2][j+h])));
const O=R(h).map(i=>R(h).map(j=>read(groups[0][i],groups[2][j])-read(groups[0][i],groups[2][j+h])));
for(let i=0;i<h;i++)for(let j=0;j<h;j++){
 const choose=term.filter(t=>t.u===units[i]&&t.v===units[j]);
 ck(near(E[i][j],choose.reduce((a,t)=>a+t.w,0))&&near(O[i][j],choose.reduce((a,t)=>a+t.w*t.e,0)),"even/odd entries");
}
const sector=E[0][0]-O[0][0],direct=term.filter(t=>t.u===1&&t.v===1).reduce((a,t)=>a+t.w*(1-t.e),0);
const neut=term.filter(t=>t.u===1&&t.v===1&&!t.e).reduce((w,t)=>w+t.w,0);
ck(near(sector,direct)&&neut>0,"remainder and neutral ramified gates");
const chi=[[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]];
for(const f of chi){
 ck(units.every((a,i)=>units.every((b,j)=>f[units.indexOf((a*b)%q)]===f[i]*f[j])),"character");
 const s=E[0].reduce((w,v,j)=>w+v*f[j],0);
 ck(E.every((row,i)=>near(row.reduce((a,b,j)=>a+b*f[j],0),s*f[i])),"character bands");
}
console.log({q,d,X,tournamentOrder:verts.length,unshiftedRemainder:sector,neutralIncluded:neut});

import assert from 'node:assert/strict';
function* parts(n,m=n){if(!n){yield [];return;}for(let i=Math.min(n,m);i>=1;i--)for(const p of parts(n-i,i))yield [i,...p];}
function* comp(n,j){if(j===1){yield [n];return;}for(let i=1;i<=n-j+1;i++)for(const p of comp(n-i,j-1))yield [i,...p];}
function perms(s){
 const ary=new Uint8Array(s),res=[];
 function walk(i,mask){if(i===s){res.push(ary.slice());return;}
  for(let u=mask;u;u&=u-1){const j=31-Math.clz32(u&-u);ary[i]=j;walk(i+1,mask^(1<<j));}
 }
 ary[0]=0;walk(1,((1<<s)-1)^1);return res;
}
function kernels(s){
 const PP=perms(s);let count=0,single;
 for(let j=1;j<=s;j++){
  const k=s+j,B=new Uint8Array(2*k),Q=B.slice();
  const D=[...comp(s,j)];
  const den=PP.length*(1<<(s-1))*D.length;
  for(const p of parts(j)){
   let t=0;
   for(const z of p){for(let i=0;i<z;i++){const u=2*(t+i)+1,v=2*(t+(i+1)%z);B[u]=v;B[v]=u;}t+=z;}
   for(let i=0;i<s;i++){const u=2*(i+j)+1,v=2*(j+(i+1)%s);B[u]=v;B[v]=u;}
   let num=0;
   for(const d of D)for(const w of PP)for(let m=0;m<(1<<s);m+=2){
    let r=0;
    for(let i=0;i<j;i++){
     let x=2*i;
     for(let z=0;z<d[i];z++){
      const y=2*(j+w[r])+(m>>r&1);
      Q[x]=y;Q[y]=x;x=y^1;r++;
     }
     Q[x]=2*i+1;Q[2*i+1]=x;
    }
    let x=0,u=0;do{x=B[Q[x]];u++;}while(x);
    if(u===k)num++;
   }
   if(j===1){single=[num,den];assert.ok(num*2<den);}
   if(p.length===s)assert.equal(num,den);
   else assert.ok(2*num<=den);
   count++;
  }
 }
 return {s,count,single};
}
for(const s of [7,8])console.log(kernels(s));
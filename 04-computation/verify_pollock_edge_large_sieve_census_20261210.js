#!/usr/bin/env node
'use strict';
const assert=require('node:assert/strict');
const MAXH=112, MAXD=4000;
function root(n){
  if(n<0n)return null;
  let a=0n,b=1n;while(b*b<=n)b*=2n;
  while(b-a>1n){const c=(a+b)/2n;if(c*c<=n)a=c;else b=c;}
  return a*a===n?a:null;
}
function verify(s,u,d,h,z){
  const m=u+u**3n/d, b=(u+s+z)/2n,c=(u+s-z)/2n;
  if((u+s+z)%2n || (u+s-z)%2n || c<=0n)return null;
  assert((m-u)*(m+b)*(m+c)===m**3n);
  assert(-u+b+c===s);
  assert(4n*s*u-3n*d===h);
  return [s,m,m-u,m+c,m+b].join(',');
}
function literal(ss){
  const s=BigInt(ss), out=[];
  for(let dd=1;dd<=MAXD;dd++)for(let uu=Math.floor(3*dd/(4*ss))+1;4*ss*uu-3*dd<=MAXH;uu++){
    const d=BigInt(dd),u=BigInt(uu),h=4n*s*u-3n*d;
    if(u**3n%d)continue;
    const z=root(4n*s*u**3n/d-3n*u*u+6n*s*u+s*s-4n*d);
    if(z!==null){const row=verify(s,u,d,h,z);if(row)out.push(row);}
  }
  return out.sort();
}
function cofactor(ss){
  const s=BigInt(ss),out=[];
  for(let hh=1;hh<=MAXH;hh++)for(let dd=1;dd<=MAXD;dd++){
    const h=BigInt(hh),d=BigInt(dd);
    if(h**3n%d || (h+3n*d)%(4n*s))continue;
    const k=h**3n/d,u=(h+3n*d)/(4n*s);
    if(u**3n%d)continue;
    const f=9n*h**4n+8n*s*s*h**3n+6n*k*h*h+24n*s*s*k*h+k*k+16n*s**4n*k;
    const den=16n*s*s*k;
    if(f%den)continue;
    const z=root(f/den);
    if(z!==null){const row=verify(s,u,d,h,z);if(row)out.push(row);}
  }
  return out.sort();
}
function det(a){
  a=a.map(r=>r.slice());let sign=1n,d=1n;
  for(let i=0;i<a.length-1;i++){
    let p=i;while(p<a.length&&a[p][i]===0n)p++;
    if(p===a.length)return 0n;
    if(p!==i){[a[i],a[p]]=[a[p],a[i]];sign=-sign;}
    for(let j=i+1;j<a.length;j++)for(let k=i+1;k<a.length;k++)
      a[j][k]=(a[j][k]*a[i][i]-a[j][i]*a[i][k])/d;
    d=a[i][i];for(let j=i+1;j<a.length;j++)a[j][i]=0n;
  }
  return sign*a.at(-1).at(-1);
}
for(let s=1n;s<=5n;s++)for(const k of [1n,2n,3n,9n,16n,32n,81n,s**4n]){
  const f=[9n,8n*s*s,6n*k,24n*s*s*k,k*k+16n*s**4n*k];
  const g=f.slice(0,4).map((v,i)=>v*BigInt(4-i));
  const a=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>i<3?(f[j-i]??0n):(g[j-i+3]??0n)));
  assert(det(a)===9n*28311552n*s**4n*k*k*(k-s**4n)**3n);
}
const rows=[];
for(let s=1;s<=3;s++){
  const a=literal(s),b=cofactor(s);
  assert.equal(JSON.stringify(a),JSON.stringify(b));
  if(s===1)assert(a.some(row=>row.startsWith('1,1377600,')));
  rows.push({s,count:a.length});
}
console.log(JSON.stringify({box:{MAXH,MAXD},rows}));

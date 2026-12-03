"use strict";
const A=require("node:assert/strict");
const con=x=>x===0n?new Map():new Map([[0,x]]);
const V=j=>new Map([[16**j,1n]]);
function plus(...p){const out=new Map();for(const a of p)for(const [k,v] of a)out.set(k,(out.get(k)??0n)+v);
for(const [k,v] of out)if(v===0n)out.delete(k);return out;}
const scl=(p,c)=>new Map([...p].map(([k,v])=>[k,c*v]).filter(([,v])=>v!==0n));
function mul(...ps){let m=con(1n);for(const p of ps){let r=new Map();for(const [e,x] of p)for(const [f,y] of m)r.set(e+f,(r.get(e+f)??0n)+x*y);m=plus(r);}return m;}
const pow=(p,k)=>mul(...Array(k).fill(p));
function divx(p,j){A.ok([...p].every(([k])=>k%16>=j));return new Map([...p].map(([k,v])=>[k-j,v]));}
const dif=(p,j)=>{const q=16**j;return new Map([...p].filter(([k])=>Math.floor(k/q)%16).map(([k,v])=>[k-q,BigInt(Math.floor(k/q)%16)*v]));};
const [x,y,z]=[0,1,2].map(V), xy=mul(x,y);
const u=plus(con(1n),xy),g=plus(con(2n),scl(xy,-4n),scl(mul(x,x,z),-1n));
const C=mul(g,x);
const X=divx(plus(scl(u,6n),scl(mul(g,pow(u,2)),-6n),mul(pow(g,2),pow(u,3)),con(2n)),1);
const Y8=divx(plus(scl(mul(pow(g,2),pow(u,4)),3n),scl(mul(g,pow(u,3)),-16n),scl(pow(u,2),12n),scl(u,8n)),2);
// Exponent packing is valid here: each variable exponent stays below 16, including in the determinant.
function det(M){return plus(...[[0,1,2,1n],[1,2,0,1n],[2,0,1,1n],[0,2,1,-1n],[1,0,2,-1n],[2,1,0,-1n]].map(([i,j,k,s])=>scl(mul(M[0][i],M[1][j],M[2][k]),s)));}
A.deepEqual([...det([C,X,Y8].map(p=>[0,1,2].map(j=>dif(p,j))))],[[0,16n]]);
const dd=p=>Math.max(...[...p.keys()].map(k=>k%16+(k>>4)%16+(k>>8)%16));A.deepEqual([C,X,Y8].map(dd),[4,11,12]);
function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
function Q(a,b=1n){if(!b)throw new Error("zero denominator");const g=gcd(a,b);return b>0n?[a/g,b/g]:[-a/g,-b/g];}
const qq=n=>Q(BigInt(n));
const add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]);
const neg=a=>[-a[0],a[1]];
const sub=(a,b)=>add(a,neg(b));
const prod=(a,b)=>Q(a[0]*b[0],a[1]*b[1]);
const div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const qp=(p,k)=>Array(k).fill(p).reduce(prod,qq(1));
const value=(p,v)=>[...p].reduce((s,[k,c])=>add(s,prod(qq(c),v.map((a,j)=>qp(a,Math.floor(k/16**j)%16)).reduce(prod))),qq(0));
const ws=[Q(-4n,7n),Q(34n,7n),qq(4),Q(-2n,7n)];
const elementary=(w,k,l=0)=>k===0?qq(1):w.slice(l).reduce((s,x,i)=>add(s,prod(x,elementary(w,k-1,l+i+1))),qq(0));
A.deepEqual([1,2].map(j=>elementary(ws,j)),[qq(8),qq(12)]);
const xt=div(elementary(ws,3),qq(4)), y8t=elementary(ws,4);
const pp=w=>add(sub(qp(w,3),prod(qq(6),qp(w,2))),prod(qq(6),w));
const xx=new Set();
for(const w of ws){
 const gamma=div(sub(xt,pp(w)),qq(2)), a=div(qq(1),gamma), b=div(sub(div(w,gamma),qq(1)),a);
 const c=div(sub(sub(qq(2),prod(qq(4),prod(a,b))),gamma),qp(a,2));
 xx.add(JSON.stringify([a,b,c],(_,v)=>typeof v==="bigint"?String(v):v));
 A.deepEqual([C,X,Y8].map(p=>value(p,[a,b,c])),[qq(1),xt,y8t]);
}
A.equal(xx.size,4);
function pathAndTrace(rows) {
 const n=rows.length, full=(1<<n)-1;
 function path(v,left){if(!left)return 1;let h=0;for(let j=0;j<n;j++)if(left & rows[v] & 1<<j)h+=path(j,left^(1<<j));return h;}
 function walk(v,w,k){if(!k)return Number(v===w);let a=0;for(let j=0;j<n;j++)if(rows[v]&1<<j)a+=walk(j,w,k-1);return a;}
 return [rows.reduce((s,_,i)=>s+path(i,full^(1<<i)),0),Array.from({length:5},(_,k)=>rows.reduce((s,_,i)=>s+walk(i,i,k+1),0))];
}
A.deepEqual(pathAndTrace([16,9,3,5,14]),[15,[0,0,12,12,15]]);
A.deepEqual(pathAndTrace([16,9,3,21,6]),[13,[0,0,12,12,10]]);
console.log("Verified the scaled Jacobian, four rational preimages, and the fourth-trace tournament collision.");

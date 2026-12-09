'use strict';

const R=n=>Array.from({length:n},(_,i)=>i);
function perms(a){return a.length?a.flatMap(x=>perms(a.filter(y=>y!==x)).map(p=>[x,...p])):[[]];}
const P=perms(R(5)), E=R(5).flatMap(i=>R(5).filter(j=>j>=i+2).map(j=>[i,j]));
const pair=(i,j)=>E.findIndex(([a,b])=>a===i&&b===j);
const A=(x,i,j)=>i===j?0:i>j?1-A(x,j,i):j===i+1?1:x>>pair(i,j)&1;
const iso=x=>Math.min(...P.map(p=>p.flatMap((i,k)=>p.slice(k+1).map(j=>A(x,i,j))).reduce((a,b)=>a*2+b,0)).flatMap(a=>[a,1023-a]));
const H=x=>P.filter(p=>p.slice(1).every((b,i)=>A(x,p[i],b))).length;
const nodes=R(64).map(iso);
function ms(s){if(!s.length)return [[]];return s.slice(1).flatMap(y=>ms(s.slice(1).filter(x=>x!==y)).map(P=>[[s[0],y],...P]));}
const M=ms(R(6));
const digs=(x,p)=>p.map(([a,b])=>(x>>a&1)+(x>>b&1));
function census(p,cut=-1){
 const D=new Map();
 for(let x=0;x<64;x++){
  const a=digs(x,p),rest=a.filter((_,i)=>i!==cut);
  if(cut>=0&&rest[0]===rest[1]&&rest[0]!==1)continue;
  const key=a.join('');if(!D.has(key))D.set(key,new Set()); D.get(key).add(nodes[x]);
 }
 const a=[...D.values()].map(s=>s.size);
 const N=new Set([...D.values()].flatMap(s=>[...s])).size;
 return [a.reduce((s,t)=>s+t,0),Math.max(...a),a.filter(n=>n>1).length,N];
}

const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const assert=(x,m)=>{if(!x)throw Error(m)};
const min=Math.min;
const p=[[0,5],[1,4],[2,3]];
eq(M.length,15);eq([...new Set(nodes)].length,10);
eq(min(...M.map(P=>census(P)[0])),39);eq(M.filter(P=>census(P)[0]===39),[p]);
eq(census(p),[39,3,11,10]);
eq([0,1,2].map(i=>census(p,i)),[[33,3,11,8],[33,3,11,9],[31,3,9,8]]);
eq(min(...M.flatMap(P=>R(3).map(i=>census(P,i)[0]))),31);
eq(min(...M.flatMap(P=>R(3).map(i=>census(P,i)).filter(a=>a[3]===9).map(a=>a[0]))),33);
const ct=R(64).filter(x=>digs(x,p).join('')==='111');
for(const x of ct){let [a,b,c]=p.map(([j])=>x>>j&1);eq(nodes[x],a^b^c?(c?8:81):64);}
const vals=[1,3,3];
const sign=m=>m%4<2?1:-1;
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const md=(x,n)=>(x%n+n)%n;
const T=x=>x%2===0?x/2:(3*x+1)/2;
const pathWord=(x,k)=>{let w='';for(let i=0;i<k;i++){w+=x%2;x=T(x);}return w;};
const bc=['000','100','010'];
function ab(w){let a=1,b=0,c=1;for(const j of w){if(j==='1'){a*=3;b=3*b+c;}c*=2;}return [a,b,c];}
for(const [i,w] of bc.entries())eq(ab(w),[[1,0,8],[3,1,8],[3,2,8]][i]);
for(let i=0;i<8;i++){const w=R(3).map(k=>i>>k&1).join('')+'000';
 const [a,b,c]=ab(w);
 assert(a+b<c,'escape tile contraction for all x>=1');
}
eq(pathWord(998001,10),'1010000001');
eq(ab('1010000001'),[27,533,1024]);eq((27*998001+533)/1024,26315);
for(let s=1;s<=4;s++){
 let ans=[0,0], actual=0;
 function gen(j,m,w,pow3){
  if(j===s){ans[0]+=sign(m);ans[1]+=sign(m)*pow3;return;}
  for(let d=0;d<3;d++)gen(j+1,m+(d===1),w+bc[d],pow3*vals[d]);
 }
 gen(0,0,'',1);
 for(let u=0;u<2*8**s;u++){const w=pathWord(u,3*s+1);if(R(s).every(i=>bc.includes(w.slice(3*i,3*i+3))))actual++;}
 eq(actual,2*3**s);
 const power=(p,s)=>R(s).reduce(q=>mul(p,q),[1,0]);
 eq(ans,[mul([1,-1],power([2,1],s))[0],mul([1,-1],power([4,3],s))[0]]);
}
const ds=[];
for(let u=-1;u<=1;u++)for(let v=-1;v<=1;v++)for(let w=-1;w<=1;w++){
 let n=u+3*v+3;if(n<0||n>6)continue;
 ds.push(3**n*37**(w+1));
}
eq(new Set(ds).size,21);eq(ds.reduce((a,b)=>a+b,0),1537851);
eq(1537851-998001,539850);eq(539850,2*3*25*59*61);
let W=0,phase=new Set();for(let i=0;i<64;i++){phase.add(W);W=md(9*W+37,64);}eq(phase.size,64);eq(W,0);
console.log('39-state exact interface, central parity, guarded Collatz, reciprocity moments, and the 998001 aliquot clock checked.');

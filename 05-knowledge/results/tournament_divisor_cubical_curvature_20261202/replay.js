'use strict';

const n=5,ed=[[5,1],[4,1],[3,1],[5,2],[4,2],[5,3]];
function board(t){let A=Array(n).fill(0);for(let i=0;i<n;i++)A[i]=(1<<i)-1;for(let k=0;k<6;k++)if(t>>k&1){const [i,j]=ed[k].map(s=>s-1);A[i]^=1<<j;A[j]^=1<<i;}return A;}
function H(A){let n=0;function f(S,i){if(!S){n++;return;}for(let j=0;j<A.length;j++)if((S>>j&1)&&(i<0||A[i]>>j&1))f(S^(1<<j),j);}f((1<<A.length)-1,-1);return n;}
const alpha=t=>[(t>>2&1)+(t>>5&1),t>>1&1,t>>3&1];
const sigma=t=> ((t>>2^t>>5)&1)?t^(1<<2)^(1<<5):t;

const ck=(b,m)=>{if(!b)throw Error(m);},D=[];
for(let a=0;a<=2;a++)for(let b=0;b<=1;b++)for(let c=0;c<=1;c++)
 if(a+b+c>0&&a+b+c<4)D.push([a,b,c]);
const le=(a,b)=>a.every((x,i)=>x<=b[i]),ss=(a,b)=>a.join()===b.join();
const lt=(a,b)=>le(a,b)&&!ss(a,b),dot=a=>a.join('');
const e=[],t=[];
for(const a of D)for(const b of D)if(lt(a,b)){
 e.push([a,b]);for(const c of D)if(lt(b,c))t.push([a,b,c]);
}
const bdy=D.filter(a=>a[0]!==1);
ck(D.length===10&&e.length===21&&t.length===12&&e.filter(([a,b])=>bdy.includes(a)&&bdy.includes(b)).length===6,'disk counts');
let p=[],q=[];
for(const a of D){
 const deg=e.filter(E=>E.includes(a)).length,curv=(a[0]===1?6:4)-deg;
 if(curv>0)(a[0]===1?p:q).push(dot(a));
}
ck(p.join()==='101,110'&&q.join()==='011,200','positive curvature sites');
const R=a=>[2-a[0],1-a[2],1-a[1]];
ck(D.filter(a=>ss(a,R(a))).map(dot).join()==='101,110','two fixed divisor vertices');
const fe=e.filter(([a,b])=>ss(R(a),b)).map(E=>E.map(dot).join('-'));
ck(fe.join()==='001-201,010-210,100-111','fixed edge midpoints');
const ft=t.filter(([a,b,c])=>ss(R(a),c)&&ss(R(b),b)).map(T=>T.map(dot).join('-'));
ck(ft.join()==='001-101-201,010-110-210,100-101-111,100-110-111','fixed line segments in the invariant triangles');
const los=new Set;let N=0,mean=[];
for(let t=0;t<64;t++){
 const x=t&1,b=t>>1&1,u=t>>2&1,c=t>>3&1,y=t>>4&1,v=t>>5&1;
 const h=H(board(t)),k=H(board(sigma(t)));
 ck(k-h===(u-v)*(b-c)*(4+2*x*y),'swap defect polynomial');
 if(h!==k){N++;los.add(dot(alpha(t)));if(t<sigma(t))mean.push((h+k)/2);}
}
ck(N===16&&[...los].sort().join()===p.join(),'only curved interior fibres');
ck(mean.sort((a,b)=>a-b).join()==='7,7,7,7,11,11,12,12','forbidden average and even quotient');
ck(H(board(2))===5&&H(board(34))===9&&(2^34)===32,'actual edge with midpoint 7');
console.log(JSON.stringify({V:D.length,E:e.length,F:t.length,positiveInterior:p,positiveBoundary:q,mean}));

'use strict';
function assert(x,msg){if(!x)throw Error(msg);}
const L=436240001,U=438263000, S=new Uint8Array(U-L+1);
for(let d=2;d*d<=U;d++){
  let f=2;while(f*f<=d&&d%f)f++;
  if(f*f>d)for(let x=Math.max(d*d,Math.ceil(L/d)*d);x<=U;x+=d)S[x-L]=1;
}
const p=[];for(let i=0;i<S.length;i++)if(!S[i])p.push(L+i);
const k=p.indexOf(436273291),l=-128,r=100000;
assert(p[k-1]===436273009&&p[k+l]===436270399&&p[k+r]===438262709,'prime endpoints');
const A=Int32Array.from(p.slice(k+l-235,k+r+1));let n=A.length;
function fold(){n--;for(let i=0;i<n;i++)A[i]=Math.abs(A[i+1]-A[i]);}
for(let d=0;d<235;d++)fold();
const need=new Int32Array(r-l+1),hot=[];
for(let t=0;t<=10;t++){
 const H=[];for(let i=0;i<n;i++)if(A[i]>4){need[i+t]=t+1;H.push([i+t+l,A[i]]);}
 hot.push(H);fold();
}
const expected=[
 [[220,6],[222,8],[226,6],[228,6],[232,12],[234,14]],
 [[222,6],[223,6],[226,6],[227,6],[228,6],[232,10],[233,10],[234,12],[235,14]],
 [[232,8],[236,12]],
 [[232,8],[233,8],[236,10],[237,12]],
 [[232,6],[234,6],[236,10],[238,10]],
 [[233,6],[234,6],[236,8],[237,8],[238,8],[239,8]],
 [[240,6]],[[240,6]],[[240,6]],[[240,6]],[]
];
assert(JSON.stringify(hot)===JSON.stringify(expected),'height census');
const u=need.findIndex(x=>x),v=need.findLastIndex(x=>x),word=[...need.slice(u,v+1)];
assert(u+l===220&&v+l===240,'support');
let row=new Map([[0,[0,1n]]]);
for(const b of [...word,0]){
 const next=new Map;
 for(let h=b;h<=10;h++)for(const [old,[cost,num]] of row){
  const c=cost+Number(h>0)+Math.max(0,old-h),p=next.get(h);
  if(!p||c<p[0])next.set(h,[c,num]);else if(c===p[0])p[1]+=num;
 }
 row=next;
}
const [cost,count]=row.get(0);
assert(cost===30&&count===6600n,'optimal count');
const g=j=>j===220?1:j>=222&&j<=223||j>=226&&j<=228?2:j>=232&&j<=240?10:0;
let cells=0;
for(let j=0;j<=r;j++)for(let d=Math.max(1,g(j));d<=Math.max(g(j),g(j-1));d++){
 cells++;assert(!hot[d].some(([x])=>x===j),'guard failure');
}
assert(cells===30,'flat representative');
console.log({span:[p[k+l],p[k+r]],cost,count:String(count),hotCounts:hot.map(a=>a.length)});

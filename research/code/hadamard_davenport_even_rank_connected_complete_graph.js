function family(d){const m=d-1,w=1<<(2*m),mask=(1<<(2*d))-1,cols=[];const add=(x,y)=>((x^y)^((x&y&0x55555555)<<1))&mask;const u=i=>1<<(2*i);let prev=0,s=0;for(let i=0;i<m;i++){let a=u(i),v=add(add(a,prev),i%2===0?3*w:w);cols.push(a,a,v,v);prev=add(prev,2*a);s=add(s,a)}let p=add(s,3*w),q=add(add(s,prev),2*w); // -s = s +2s, prev =2s
cols.push(p,q,w);
let A=new Float64Array(4**d);A[0]=1;
for(let c of cols){let B=A.slice();for(let j=0;j<A.length;j++)B[add(j,c)]+=A[j];A=B}
return {d,len:cols.length,N0:A[0],Nexpected:2**(d-1),min: A.reduce((a,b)=>Math.min(a,b),Infinity),columns:cols.map(c=>Array.from({length:d},(_,i)=>c>>(2*i)&3).join(""))};
}
for(let d of [2,4,6,8,10]){let r=family(d);if(r.N0!==r.Nexpected||r.min!==r.Nexpected)throw Error('count '+d);console.log(r)}
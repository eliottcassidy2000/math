function verify(d){
 let m=d-1,w=1<<(2*m),mask=(1<<(2*d))-1,add=(a,b)=>((a^b)^((a&b&0x55555555)<<1))&mask,neg=a=>add(a,add(a,a));
 let s=0,prev=0,cols=[];for(let i=0;i<m;i++){let a=1<<(2*i),v=add(add(a,prev),i%2===0?3*w:w);cols.push(a,a,v,v);prev=add(prev,2*a);s=add(s,a)}cols.push(add(s,3*w),add(add(s,prev),2*w),w);let tests=0;
 for(let t=0;t<=d-2;t++)for(let choice=0;choice<(1<<t);choice++){
  let removed=Array.from({length:t},(_,i)=>4*i+2*(choice>>i&1)),R=removed.map(i=>cols[i]),A=new Float64Array(4**d);A[0]=1;
  for(let i=0;i<cols.length;i++)if(!removed.includes(i)){let B=A.slice();for(let j=0;j<A.length;j++)B[add(j,cols[i])]+=A[j];A=B}
  let want=new Set([0]);for(let c of R)for(let x of [...want])want.add(add(x,neg(c)));
  let min=2**(d-t-1),E=A.reduce((s,a,i)=>(a===min?s.add(i):s),new Set);if(E.size!==want.size||[...E].some(x=>!want.has(x)))throw Error("E");
  for(let a0 of want){let a=neg(a0);if(!a)continue;let B=A.slice();for(let j=0;j<A.length;j++)B[add(j,a)]+=A[j];let E2=B.reduce((s,v,i)=>(v===2*min?s.add(i):s),new Set);let want2=new Set([...want].filter(x=>want.has(add(x,a0))));if(E2.size!==want2.size||[...E2].some(x=>!want2.has(x)))throw Error("E2");tests++}
 }
 return {d,tests};
}
console.log(verify(4),verify(6));
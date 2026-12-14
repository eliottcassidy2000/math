function f(q,m){q=BigInt(q); const pow=(a,n)=>a**BigInt(n);const G=j=>(pow(q,j)-1n)/(q-1n);const S=Array(m+1).fill(0n);let C=1n;S[0]=-pow(q,m-1)*G(m);
for(let h=1;h<=m;h++){C=C*BigInt(m-h+1)/BigInt(h);let s=Math.min(h,m-1), H=pow(q-1n,h-1),E=(H-((-1n)**BigInt(h-1)))/q, A=C*pow(q,m-1)*H,B=C*pow(q,m)*E; S[s-1]+=A*G(s);S[s]+=A*(G(m)-G(s)); S[h-1]-=B*G(h); S[h]-=B*(G(m)-G(h));}
const O=S.map((x,j)=>x/pow(q,j)).reverse();
return Array.from({length:m+3},(_,i)=>O.reduce((a,b,j)=>a+b*BigInt(Math.max(0,i+1-j)),0n));}
for (const q0 of [2,3,4,5,7,8,9,11,13,17,25,31]) {
  const q=BigInt(q0);
  for (let m=3;m<=170;m++) {
    const exact=(q-1n)**BigInt(m-2)*(q**BigInt(m-1)*(BigInt(m-2)*q+1n)-BigInt(m-1)*q);
    if(f(q0,m)[m-1]!==exact)throw Error(q0+":"+m);
  }
  const m=400, a=f(q0,m);
  let run=0; while(run<m&&a[m-1-run]*(-1n)**BigInt(run)>0n)run++;
  console.log({q:q0,alternatingSuffix:run});
}

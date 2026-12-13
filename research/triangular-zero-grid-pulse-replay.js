function run(){
const A=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
const P=(a,n)=>n+a*n*(n-1)/2;
function chk(b,...m){if(!b)throw Error(m.join(" "));}
let grids=0,seams=0,clocks=0;
for(let j=-100;j<=100;j++){
  const F=i=>(i+j-1)*(i-j)/2;
  let row=[];for(let i=-120;i<=120;i++)row.push(Math.abs(F(i)));
  chk(A(row).every((v,i)=>v===Math.abs(i-120)),"grid A",j);
  chk(A(A(row)).every(v=>v===1),"grid A^2",j);
  chk(A(A(A(row))).every(v=>v===0),"grid A^3",j);grids++;
}
for(let a=1;a<=8;a++)for(let k=2;k<=48;k++){
  const g=1+a*k;
  for(let h=0;h<=g;h++){
    const d=2*Math.min(h,g-h), c=P(a,k)+h;
    let row=Array.from({length:k+9},(_,i)=>Math.abs(P(a,i)-c));
    let third=A(A(A(row)));
    let target=[Math.abs(Math.abs(a-d)-a),2*Math.min(a,d),d];
    chk(third.every((v,i)=>v===(target[i-k+2]??0)),"seam",a,k,h);
    for(let t=0;t<=k+2;t++){chk(third[k]===d,"right",a,k,h,t);third=A(third.concat(0));}
    seams++;
  }
}
for(let k=2;k<=256;k++){
  let r=Array.from({length:k+1},(_,i)=>i>=k-1?2:0);
  let Q=1;while(Q<=k)Q*=2;
  const obs=[];
  for(let t=0;t<2*Q;t++){obs.push(r[0]);chk(r[0]===2*(+(((t+1)&k)===k)),"Lucas",k,t);r=A(r.concat(0));}
  chk(obs.slice(0,Q).every((v,t)=>obs[t+Q]===v),"period",k);
  chk(obs.slice(0,Q/2).some((v,t)=>obs[t+Q/2]!==v),"least",k);clocks++;
}
return {grids,seams,clocks};
}
console.log(run());

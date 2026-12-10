// Exact half-integer policy for the Boolean staircase over Q symbols.
'use strict';
for(let Q=2;Q<=256;Q++){
  const m=Math.floor(Q/2),fold=m+1;
  const p=i=>Math.min(i,fold);
  const f=(i,j)=>+(i+j<=Q+1);
  const W=(i,j)=>(i-j)*f(i,j);
  const residual=(i,j)=>W(i,j)-p(i)+p(j);
  function g(i,j){ // twice the centered horizontal rate
    const r=residual(i,j);
    if(r)return Math.sign(r);
    if(i===j)return 0;
    if(i>j)return -g(j,i);
    if(j<=m)return 1;
    if(i>fold)return -1;
    if(Q%2&&j===fold)return 1;
    if(Q%2&&i===fold)return 1;
    return 0;
  }
  let w=0,du=0,num=0;
  for(let i=1;i<=Q;i++){
    let row=0;
    for(let j=1;j<=Q;j++){
      const k=g(i,j);
      if(k!==-g(j,i))throw Error('antisymmetry or tie definition');
      row+=k;w+=W(i,j)*k;
      if(i<j)du+=Math.abs(residual(i,j));
      const u=f(i,j),H=(Q+1-i)+u*(Q-2*(Q+1-i)),
           V=(Q+1-j)+u*(Q-2*(Q+1-j));
      num+=(1+k)*H+(1-k)*V;
    }
    if(row)throw Error('stationarity '+Q+' '+i+' '+row);
  }
  const target=Q%2?m*(m+1)*Q/6:m*(m*m-1)/3;
  if(du!==target||w!==2*du||num!==4*(Q*(Q*Q-1)/6+du))throw Error('objective');
}
console.log('Exact policy/dual equality over every alphabet size 2 through 256.');

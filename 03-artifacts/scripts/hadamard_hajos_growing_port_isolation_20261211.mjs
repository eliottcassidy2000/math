import assert from 'node:assert/strict';
function matchingGraph(m){
 const rows=[],a=[],n=2*m;
 (function rec(mask){
  if(!mask){rows.push(a.slice());return;}
  const i=31-Math.clz32(mask&-mask);mask^=1<<i;
  for(let u=mask;u;u&=u-1){const j=31-Math.clz32(u&-u);a[i]=j;a[j]=i;rec(mask^(1<<j));}
 })((1<<n)-1);
 return rows.map(x=>rows.map(y=>{let i=0,j=0;do{i=x[y[i]];j++;}while(i);return +(j===m);}));
}
function check(m,k){
 const A=matchingGraph(m),N=A.length,D=A[0].reduce((x,y)=>x+y);
 const p=1-D/N;let Z=0,S=0,LL=0,LR=0;
 const v=[];
 (function rec(i){
  if(i<2*k){for(let a=0;a<N;a++){v[i]=a;rec(i+1);}return;}
  const l=[],r=[];
  for(let j=0;j<k;j++){
   l[j]=+Array.from({length:k},(_,z)=>A[v[j]][v[k+z]]).every(b=>!b);
   r[j]=+Array.from({length:k},(_,z)=>A[v[k+j]][v[z]]).every(b=>!b);
  }
  Z++;S+=l[0];LL+=l[0]*l[1];LR+=l[0]*r[0];
 })(0);
 let pair=0;
 for(let a=0;a<N;a++)for(let b=0;b<N;b++){
  let codegree=0;for(let j=0;j<N;j++)codegree+=A[a][j]*A[b][j];
  pair+=((N-2*D+codegree)/N)**k/N**2;
 }
 assert.ok(Math.abs(S/Z-p**k)<1e-12);
 assert.ok(Math.abs(LL/Z-pair)<1e-12);
 assert.ok(Math.abs(LR/Z-p**(2*k-1))<1e-12);
 console.log({m,k,Z,isolation:S/Z,sameSide:LL/Z,oppositeSide:LR/Z});
}
check(2,3);check(3,2);
// Run with node; argument 10 includes the more expensive rank-ten run.
function smith(r, S){
 const n=1<<r, A=Array.from({length:n-1},(_,i)=>Uint16Array.from(S,a=>parity((i+1)&a)));
 function parity(x){let b=0;while(x){x&=x-1;b^=1}return b}
 const out=Array(r).fill(0);
 for(let k=0;k<S.length;k++){
  let b=n,I,J;
  seek:for(let i=k;i<A.length;i++)for(let j=k;j<S.length;j++){const x=A[i][j],f=x&-x;if(f&&f<b){[b,I,J]=[f,i,j];if(b===1)break seek}}
  if(b===n)throw Error('singular');
  [A[k],A[I]]=[A[I],A[k]];
  if(J!==k)for(const row of A)[row[k],row[J]]=[row[J],row[k]];
  const t=A[k][k]/b;let inv=1;while((t*inv)&(n-2))inv+=2;
  for(let i=k+1;i<A.length;i++)if(A[i][k]){const x=(A[i][k]/b*inv)&(n-1);for(let j=k;j<S.length;j++)A[i][j]=(A[i][j]-x*A[k][j])&(n-1);}
  out[Math.log2(b)]++;
 }return out
}
function Q(x,r,e){let a=0;for(let i=0;i<r;i+=2){const y=x>>i&1,z=x>>(i+1)&1;a^=(y&z)^((e&&i===r-2)?y^z:0);}return a}

const max=Number(process.argv[2]||8);
for(let r=4;r<=max;r+=2)for(const e of [0,1])for(const v of [0,1]){
 const S=Array.from({length:(1<<r)-1},(_,i)=>i+1).filter(a=>Q(a,r,e)===v);
 const a=smith(r,S);
 if(r>=6&&(!v||r>=8)&&a.slice(r-3).some(Boolean))throw Error('top-layer obstruction failed');
 if(r===6&&v&&a[3]!==1)throw Error('six-bit complement control');
 console.log({r,e,v,smith:a});
}

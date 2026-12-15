// Node.js: exact named carry-bit extremum for 2..4 starts, depth 32.
const k=5,N=1<<k;
function pop(x){let n=0;for(;x;x&=x-1)n++;return n;}
const banks=Array.from({length:k},(_,t)=>Array.from({length:N},(_,u)=>{
  let mask=0n;
  for(let v=0;v<=u;v++)if(pop(v)+pop(u-v)-pop(u)<=t)mask|=1n<<BigInt(v);
  return Array.from({length:3*N+1},(_,i)=>mask<<BigInt(i));
}));
const lut=new Uint8Array(65536);
for(let i=1;i<lut.length;i++)lut[i]=lut[i>>1]+(i&1);
function size(x){let n=0;while(x){n+=lut[Number(x&65535n)];x>>=16n}return n;}
function score(A){let partial=0;return banks.map(M=>{
  for(const row of M){let z=0n;for(const a of A)z|=row[a];partial+=size(z);}
  return partial;
});}
const expected={
  2:[[365,832,1365,1925,2485],[1,17,33,49,80]],
  3:[[447,984,1567,2159,2751],[3,29,63,113,151]],
  4:[[516,1110,1734,2358,2982],[6,34,55,85,116]]
};
for(let m=2;m<=4;m++){
  let I=score([...Array(m).keys()]), best=Array(k).fill(Infinity);
  let runner=Array.from({length:k},()=>[]), count=0,A=[0];
  function visit(){
    if(A.length<m){
      let x=A.at(-1);
      for(let d=1;d<=N;d++){A.push(x+d);visit();A.pop();}
      return;
    }
    count++;
    if(A.at(-1)===m-1)return;
    const values=score(A);
    for(let t=0;t<k;t++){
      const delta=values[t]-I[t];
      if(delta<best[t]){best[t]=delta;runner[t]=[];}
      if(delta===best[t])runner[t].push(A.slice());
    }
  }
  visit();
  if(JSON.stringify([I,best])!==JSON.stringify(expected[m]))throw Error("budget");
  if(count!==N**(m-1))throw Error("placements");
  if(!runner.at(-1).every(A=>A.at(-1)===m))throw Error("runner gap");
  console.log(JSON.stringify({m,count,I,best,runner}));
}

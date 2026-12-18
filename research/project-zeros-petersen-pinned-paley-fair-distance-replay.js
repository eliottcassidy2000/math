const pop=x=>x?1+pop(x&(x-1)):0;
const Q=[...new Set(Array.from({length:18},(_,i)=>(i+1)**2%19))];
const P=Array.from({length:19},(_,i)=>i).filter(x=>!Q.includes(x));
const C=Array.from({length:18},(_,i)=>Q.reduce((s,q)=>{
  const j=P.indexOf((q+i+1)%19);
  return j<0?s:s|(1<<j);
},0));
const R=[...Array.from({length:5},(_,i)=>32|(1<<i)|(1<<((i+1)%5))),...Array.from({length:5},(_,i)=>(1<<i)|(1<<((i+1)%5))|(1<<((i+3)%5)))];
const order=[5,0,8,6,3,9,2,4,7,1], pin=[0,3,6,8,15], flip=6, swap=[5,1,3,2,4,0];
const assert=(b)=>{if(!b)throw Error("Bad certificate");};
const bank=(permuted)=>C.map((x,j)=>
  order.reduce((s,k,i)=>{
    const u=permuted?R.indexOf(swap.reduce((s,v,b)=>s|((R[i]>>b&1)<<v),0)):i;
    assert(u>=0);
    const f=pin.indexOf(j);
    return s|(((x>>order[u]&1)^(f<0?0:(flip>>f)&1))<<i);
  },0));
const U=bank(false),V=bank(true);
for(let f=0;f<5;f++)assert(U[pin[f]]===R.reduce((s,x,i)=>s|((x>>f&1)<<i),0));
assert(V[pin[0]]===R.reduce((s,x,i)=>s|((x>>5&1)<<i),0));
for(const A of [U,V]){assert(A.every(x=>pop(x)===5));for(let i=0;i<10;i++)for(let j=0;j<i;j++)assert(A.filter(x=>((x>>i)^(x>>j))&1).length===10);}
console.log("All fair splits, all 45 distances per block, and all physical pins verified.");
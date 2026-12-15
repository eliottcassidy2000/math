const mod=(v,m)=>(v%m+m)%m;
const color=(k,z)=>{
  let a=Array(k+2).fill(1);z.forEach(i=>a[i]=0);
  return a.map((_,i)=>a.reduce((v,x,j)=>v^((i&j)===j?x:0),0)).join("");
};
const make=(k,r,z,E)=>{
  const c=k+1,M=2**k-r;
  const X=[Array(c+2).fill(1),Array.from({length:c+1},(_,i)=>z.includes(i)?0:2)];
  if(E){
    const t=Math.ceil(Math.log2(E)), D=Array(t+1).fill(0);D[t]=E;
    for(let j=t;j>=2;j--)D[j-1]=Math.min(D[j],2**j-D[j]);
    if(X[1].at(-1)!==2-D[1])throw Error("incorrect edge bit");
    for(let j=2;j<=c;j++){
      const prev=X[j-1];X[j]=prev.slice(1).map((v,i)=>prev[i]+((j<=t&&i===prev.length-2&&D[j]>2**(j-1))?-v:v));
    }
  }else for(let j=2;j<=c;j++){const prev=X[j-1];X[j]=prev.slice(1).map((v,i)=>prev[i]+v);}
  const [A,B]=X[c];if(B!==2*M||B>A)throw Error("not an alias");
  if(mod(A+B,M)!==mod(A-B,M)||X.flat().some(x=>x<0))throw Error("bad construction");
  return color(k,z);
};
let checks=0;
for(let k=3;k<=16;k++){
 for(let r=1;r<k;r+=2)for(const z of [[k+1],[0,k+1]]){make(k,r,z,2*r);checks++}
 if(k>=5&&k%2===1){
  const zs=[[k+1],[0,k+1],[1],[k],[0,k]], E=[2*k,2*k,2*(k-1),0,0];
  const cs=zs.map((z,i)=>make(k,k,z,E[i]));
  if(new Set(cs).size!==5)throw Error("five colors");
  checks+=5;
 }
}

console.log({checks});

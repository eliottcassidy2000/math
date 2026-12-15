function recover(x){
 const k=x.length,C=Array.from({length:k},(_,i)=>[[i,0]]),out=Array(k).fill(-1);let reads=0;
 function ask(a,b){if(a===b)throw Error("repeat endpoint");reads++;return x[a]+x[b];}
 function fix(L,c){for(const [i,p] of L)out[i]=p^c;}
 while(C.length>1){
  const A=C.shift(),B=C.shift(),s=ask(A[0][0],B[0][0]);
  if(s===1)C.push([...A,...B.map(([j,b])=>[j,b^1])]);
  else {fix(A,s/2);fix(B,s/2);}
 }
 if(C.length){
  const A=C.pop(),a=A[0][0],b=out.findIndex(v=>v>=0);
  if(b>=0)fix(A,ask(a,b)-out[b]);
  else{
    let first=[],other=[];
    for(const e of A)(e[1]?other:first).push(e[0]);
    const E=first.length>=2?first:other;
    fix(A,(ask(E[0],E[1])/2)^(E===other?1:0));
  }
 }
 if(String(out)!==String(x))throw Error("incorrect");
 return reads;
}
function choose(n,k){if(k>n||k<0)return 0;let ans=1;for(let i=1;i<=k;i++)ans=ans*(n-i+1)/i;return ans;}
let checked=0;
for(let k=3;k<=15;k++){
 let hist=Array(k+1).fill(0),sum=0;
 for(let j=0;j<2**k;j++){
  const t=recover(Array.from({length:k},(_,i)=>(j>>i)&1));hist[t]++;sum+=t;checked++;
 }
 for(let t=0;t<=k;t++){
  const actual=hist.slice(t+1).reduce((s,v)=>s+v,0)/2**k;
  let model=0;for(let b=0;b<=t&&t+b<k;b++)model+=choose(t,b)/2**t;
  if(actual!==model)throw Error([k,t,actual,model]);
 }
 if(Math.abs(sum/2**k-(2*k/3+2/9-(2/9)*(-.5)**k))>1e-12)throw Error("mean");
}
console.log({checked});

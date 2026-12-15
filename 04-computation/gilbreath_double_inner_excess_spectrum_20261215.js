function bank(b,T){
 let s=new Map([[b,0n]]);
 for(let j=3;j<=T;j++){
  const C=2**(j-1)-2*j+4;
  for(const [v,w] of [...s])if(!s.has(C-v))s.set(C-v,w|(1n<<BigInt(j)));
 }
 return s;
}
let checks=0,accepted=0;
for(let d=0;d<=90;d++){
 let k=2*d+10;if(k%2!==d%2)k++;const c=k+1, r=k+1+d;
 const b=d%2,s=bank(b,Math.ceil(Math.log2(d+2))+5), mask=s.get(d);
 checks++;
 if(mask===undefined)continue;accepted++;
 let X=Array.from({length:k+2},(_,i)=>i===1||i===k||(i===k+1&&b)?0n:2n);
 for(let j=2;j<=c;j++){
  const minus=Boolean(mask&(1n<<BigInt(j)));
  X=X.slice(1).map((v,i)=>X[i]+(minus&&i===X.length-2?-v:v));
  if(X.some(x=>x<0n))throw Error("illegal folded value");
 }
 const C=1n<<BigInt(k+1);
 if(X[1]!==C-2n*BigInt(r)||X[0]!==C-2n*BigInt(k+1))throw Error("wrong defect");
}
if(bank(1,10).has(5))throw Error("first odd hole");

console.log({checks,accepted});

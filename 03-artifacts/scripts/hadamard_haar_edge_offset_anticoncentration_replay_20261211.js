const two=n=>1n<<BigInt(n),three=n=>3n**BigInt(n);
let tested=0,stair=0;
for(let n=2;n<=24;n++)for(let b=0;b<=4;b++)for(let d=0;d<=8;d++){
 function probe(I){
  let D=0,j=0,S=0n;
  for(let i=1;i<=n;i++){
   while(j<I.length&&I[j]===i){D++;j++;}
   if(i===n)D+=d;
   S+=three(i)*two(n+b+d-i-D);
  }
  let s=three(n)*(two(d+1)+1n)-3n*two(n+b+d);
  for(let r=1;r<=b;r++){let i=I[r-1];s+=three(i)*two(n+b+d-r-i+1);}
  if(S!==s)throw Error([n,b,d,I]);
  if(b===2&&d===0&&n>=8){
    const D0=3n*two(n+b), base=three(n)*3n;
    const tally=[-1,0,1,2,4,10,30].map(m=>s>=base+BigInt(m)*D0);
    const H=I.map((i,j)=>[three(i-1),two(i+j)]); // 2^(-r) * (3/2)^(i-1)
    const stairRead=[-1,0,1,2,4,10,30].map(m=>
       H[0][0]*H[1][1]+H[1][0]*H[0][1]>=BigInt(m+1)*H[0][1]*H[1][1]);
    if(tally.some((x,i)=>x!==stairRead[i]))throw Error('stair');
    stair+=tally.length;
  }
  tested++;
 }
 for(let k=0;k<Math.min(16,(n-1)**b);k++){
   const I=Array.from({length:b},(_,j)=>1+((k*(j+2)+j*j+k*k)%(n-1))).sort((a,b)=>a-b);
   probe(I);
 }
}
console.log({tested,stair});

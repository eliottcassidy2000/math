const prime=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true};
const cases=[
 {L:4,h:2,m:[3],t:4,S:197,U:[42,217],starts:[54629,281429],a:1,p:53,q:6829},
 {L:8,h:4,m:[14,70],t:3,S:65,U:[54649,281274],starts:[11804249,60755249],a:0,p:15739,q:15188813}
];
for(const z of cases){
 let values=[];
 for(let a=0;a<2**z.L;a++){
  const I=Array.from({length:z.L},(_,i)=>i).filter(i=>(a>>i)&1);
  if(I.length!==z.h||z.m.some((x,j)=>I.reduce((s,i)=>s+i**(j+1),0)!==x))continue;
  values.push(I.reduce((s,i)=>s+6**i,0));
 }
 values.sort((a,b)=>a-b);
 if(String(values)!==String(z.U))throw Error("fiber");
 const N=values.map(u=>u*6**z.t+z.S);
 if(String(N)!==String(z.starts)||z.S+2>=6**z.t||!N.every(x=>prime(x)&&prime(x+2))||!prime(z.p)||!prime(z.q))throw Error("primality or suffix");
 const A=N[z.a],B=N[1-z.a];
 if((A+1)%z.p||(A+1)%(z.p*z.p)===0||(B+3)%z.q||(B+3)%(z.q*z.q)===0||
 (B+1)%z.p===0||(A+3)%z.q===0)throw Error("prime marks");
}
for(let d=1;d<=9;d++){
 const H=2**d, U=[[],[]];
 for(let x=0;x<2*H;x++)U[x.toString(2).replaceAll("0","").length%2].push(BigInt(x));
 for(let j=0n;j<=d;j++){
  let s=U.map(X=>X.reduce((v,x)=>v+x**j,0n));if(s[0]!==s[1])throw Error("Prouhet");
 }
 const max=BigInt(H)*BigInt(3*H-1)/2n;
 if(max-U[0].reduce((s,x)=>s+x,0n)!==BigInt(H*H/2))throw Error("deficit");
}
console.log("Two exact actual-twin fibers and nine Prouhet orders pass.");

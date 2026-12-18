const legal=[[0,1,22],[0,1,24],[0,1,28],[0,2,17],[0,2,20],[0,2,25],[0,3,22],[0,3,24],[0,4,19],[0,4,26],[0,5,19],[0,5,20],[0,6,20],[0,6,24],[0,8,21]];
const E=Array.from({length:15},()=>Array(15).fill(-1));
for(let j=0;j<15;j++)for(let a=0;a<3;a++)for(let b=a+1;b<3;b++){
 const x=legal[j][a],y=legal[j][b],d=y-x;
 E[Math.min(d,31-d)-1][j]=d<=15?x:y;
}
let log=[],v=1;
for(let i=0;i<15;i++){log[Math.min(v,31-v)-1]=i;v=3*v%31;}
const charges=[
 [9n,1n,log.map(i=>7n**BigInt(i)%9n)],
 [961n,652n,[531n,543n,924n,343n,764n,410n,484n,938n,71n,948n,320n,524n,842n,820n,1n]],
 [30319n,24653n,[17756n,22992n,23885n,27891n,182n,7594n,16775n,26977n,17006n,24478n,11719n,10425n,10789n,24690n,1n]],
 [1127075101516813n,65239112730078n,[414775970212193n,395649094316413n,436452692175717n,580149785049811n,1017935205468952n,943813177836343n,386968014818382n,158957889826629n,658576220905832n,807618848810235n,741324661290958n,789340148671048n,616698563389947n,167776242918458n,1n]]
];
for(const [q,g,h] of charges){
 const roots=[1n];for(let j=1;j<=31;j++)roots.push(roots[j-1]*g%q);
 if(roots[31]!==1n||h[14]%q===0n)throw Error("invalid character");
 // At 9 the last coordinate need not be the normalization, but every coefficient is a unit.
 for(let j=0;j<15;j++){
  let x=0n;for(let d=0;d<15;d++)if(E[d][j]>=0)x+=h[d]*roots[E[d][j]];
  if(x%q)throw Error("nonzero legal triangle");
 }
}
const steps=[[4000303,502893],[4000489,2061199],[4000861,1635289],[4001357,1046246],[4001791,2599958],[4002101,3470906],[4002721,1123035],[4002907,1740831],[4004023,1037026],[4005821,2559414],[4006007,2086673],[4007123,734350],[4008239,2661133],[4008673,3745503],[4009417,2202197],[4009913,1117118],[4010161,3404386]];
const isprime=p=>{if(p%2===0)return p===2;for(let j=3;j*j<=p;j+=2)if(p%j===0)return false;return true;};
let M=1n,u=0n;
for(const [p,expected] of steps){
 if(p%31!==1||!isprime(p)||p*p>Number.MAX_SAFE_INTEGER)throw Error("invalid CRT prime");
 function pow(x,e){let y=1;while(e){if(e%2)y=y*x%p;x=x*x%p;e=Math.floor(e/2);}return y;}
 let g=1;for(let s=2;g===1;s++)g=pow(s,(p-1)/31);
 let W=1;
 for(let s=0,t=1;s<31;s++,t=t*g%p){
   const P=[1];for(let j=1;j<31;j++)P.push(P[j-1]*t%p);
   let A=E.map(r=>r.map(x=>x<0?0:P[x])),det=1;
   for(let j=0;j<15;j++){
     let i=j;while(i<15&&!A[i][j])i++;
     if(i===15){det=0;break;}
     if(i!==j){[A[i],A[j]]=[A[j],A[i]];det=p-det;}
     const a=A[j][j],b=pow(a,p-2);det=det*a%p;
     for(let i=j+1;i<15;i++){let f=A[i][j]*b%p;
       for(let k=j+1;k<15;k++)A[i][k]=(A[i][k]+p-f*A[j][k]%p)%p;
     }
   }
   W=W*det%p;
 }
 if(W!==expected)throw Error("block determinant");
 const pp=BigInt(p);
 const w=(W+p-Number(u%pp))%p*pow(Number(M%pp),p-2)%p;
 u+=M*BigInt(w);M*=pp;
}
if(M<=2n*3n**233n)throw Error("CRT bound");
const D=u>M/2n?u-M:u;
if(-D!==2n**30n*9n*961n*30319n*1127075101516813n)throw Error("determinant");

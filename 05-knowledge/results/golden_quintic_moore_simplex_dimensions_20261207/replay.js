/* node replay.js */
function ok(x,m){if(!x)throw Error(m);}
const D5=x=>x**5-5*x**3+5*x;
const zero=n=>Array.from({length:n},()=>Array(n).fill(0));
function graph(d){const n=d*d+1,A=zero(n);
 const put=(i,j)=>{if(i===j)throw Error("loop");A[i][j]=A[j][i]=1;};
 if(d===2){for(let i=0;i<5;i++)put(i,(i+1)%5);}
 if(d===3){let v=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)v.push([i,j]);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!v[i].some(x=>v[j].includes(x)))put(i,j);}
 if(d===7){for(let i=0;i<5;i++)for(let j=0;j<5;j++){
   put(5*i+j,5*i+(j+1)%5);
   put(25+5*i+j,25+5*i+(j+2)%5);
   for(let k=0;k<5;k++)put(5*i+j,25+5*k+(i*k+j)%5);
 }}
 return A;
}
function mul(A,B){return A.map(r=>r.map((_,j)=>r.reduce((s,v,i)=>s+v*B[i][j],0)));}
let ret=[];
for(let d of [2,3,7]){
 const A=graph(d),n=A.length,A2=mul(A,A),A3=mul(A2,A),A5=mul(A2,A3);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
   ok(A2[i][j]+A[i][j]===1+(i===j?d-1:0),"Moore equation");
   const lhs=A5[i][j]-5*A3[i][j]+5*A[i][j];
   const rhs=(d-2)**2*A[i][j]-(i===j?2*(d-1)*(d-3):0)+d**3-7*d+6;
   ok(lhs===rhs,"quintic identity");
 }
 ret.push([d,n,n*d*(d-1)**2/10]);
}
function X(d,j){if(!j)return 0;let a=1;for(let t=1;t<=d;t++)a=a*(j+t-1)/t;return Math.round(a);}
function shelf(d){let a=[];for(let j=0;X(d,j)<=61;j++)a.push(X(d,j));return a;}
let reach=new Set;for(let a of shelf(2))for(let b of shelf(3))for(let c of shelf(6))reach.add(a+b+c);
for(let m=0;m<61;m++)ok(reach.has(m),"mixed simplex prefix");
ok(!reach.has(61)&&X(18,2)+X(36,2)===56,"56/61");
ok(X(2,2)+X(3,1)+X(6,1)+X(18,2)+X(36,2)===61,"positive 61 repair");
ok(D5(3)===123&&D5(3)===2*61+1,"golden constant");
console.log({actualMooreGraphs:ret,conditional57Pentagons:3250*57*56**2/10,firstBaseMiss:61});

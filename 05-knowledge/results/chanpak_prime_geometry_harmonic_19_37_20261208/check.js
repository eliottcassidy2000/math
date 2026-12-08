// Node.js exact arithmetic: apex words, prime phases, and binary partitions.
function eq(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({a,b}));}
function H(w){
 let H=1,q=0;
 for(let i=0;i<w.length;i++){
   if(w[i]==="1")H+=q+(w[i-1]==="0");
   q=2*q+(w[i]==="0");
 }
 return H;
}
function rows(w){
 let n=w.length+1,A=Array(n).fill(0);
 for(let j=1;j<n;j++)if(w[j-1]==="1")A[j]|=1;else A[0]|=1<<j;
 for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)A[i]|=1<<j;
 return A;
}
function paths(A){
 const n=A.length,dp=Array.from({length:1<<n},()=>new Int32Array(n));
 for(let i=0;i<n;i++)dp[1<<i][i]=1;
 for(let t=1;t<1<<n;t++)for(let i=0;i<n;i++)if(dp[t][i])
  for(let j=0;j<n;j++)if(!(t>>j&1)&&(A[i]>>j&1))dp[t|1<<j][j]+=dp[t][i];
 return dp.at(-1).reduce((a,b)=>a+b,0);
}
function chart(a){
 const out=[];
 for(let L=1;L<=a;L++)if(a%L===0){
   const B=a/L-1,u=L.toString(2).replaceAll("1","*").replaceAll("0","1").replaceAll("*","0");
   const v=B===0?"":B.toString(2).split("").reverse().join("");
   const b=H(u)+H(v)-L;
   for(let r=1;r<=8;r++)eq(H(u+"1".repeat(r)+v),a*2**r+b);
   out.push([L,B,b]);
 }
 return out;
}
eq(chart(9),[[1,8,9],[3,2,1],[9,0,-3]]);
eq(chart(63),[[1,62,33],[3,20,17],[7,8,3],[9,6,1],[21,2,-9],[63,0,-61]]);
for(let k=0;k<=8;k++)eq(paths(rows("00"+"1".repeat(k+1)+"01")),18*2**k+1);
for(const [q,a,D] of [[19,0,18],[37,1,36],[5,3,4],[17,4,8]]){
 let x=1;
 for(let k=0;k<3*D;k++){eq((18*x+1)%q===0,k%D===a);x=x*2%q;}
}
let phases=0;
for(let k=0;k<72;k++)phases+=+(k%18!==0&&k%36!==1&&k%4!==3&&k%8!==4);
eq(phases,40);
for(let m=1;m<=12;m++){
 const sets=Array.from({length:3},()=>[0]);
 const owner=[0,1,0,1,0,2];
 for(let j=0;j<m;j++){const S=sets[owner[j%6]];S.push(...S.map(x=>x+2**j));}
 const hist=new Uint8Array(1<<m);
 for(const a of sets[0])for(const b of sets[1])for(const c of sets[2])hist[a+b+c]++;
 if(hist.some(x=>x!==1))throw Error(m);
}
console.log("Literal apex rays, primitive phases and exact partitions checked.");

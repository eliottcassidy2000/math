function check(b){if(!b)throw Error("replay");}
function paths(a){
 const n=a.length,M=1<<n,dp=Array.from({length:M},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)dp[1<<i][i]=1n;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++)if(dp[m][i])for(let j=0;j<n;j++)if(!(m>>j&1)&&a[i][j])dp[m|1<<j][j]+=dp[m][i];
 return dp[M-1].reduce((x,y)=>x+y,0n);
}
function pair(u){
 const g=2*Math.abs(u);let W=1;while(2*W<=g+2)W*=2;
 let j=1;while(2**(j-1)<W)j++;
 if(g===0){
   const a=Array.from({length:4},()=>Array(4).fill(false));
   a[0][1]=a[0][2]=a[1][2]=a[2][3]=a[3][0]=a[3][1]=true;
   const x=paths(a);a[0][1]=false;a[1][0]=true;
   return [x,paths(a)];
 }
 const n=j+3,ap=n-1,selected=new Set([0]);let q=g+2-W;
 for(let i=1;i<j;i++){let t=j-i,w=t<=2?2:2**(t-1);if(q>=w){selected.add(i);q-=w;}}
 check(q===0);selected.add(j);
 const a=Array.from({length:n},(_,i)=>Array.from({length:n},(_,k)=>i<k));
 for(const i of selected){a[ap][i]=true;a[i][ap]=false;}
 const x=paths(a);a[ap][j]=false;a[j][ap]=true;const y=paths(a);
 return u<0?[y,x]:[x,y];
}
for(let i=-80;i<=80;i++){const [x,y]=pair(i);check(y-x===2n*BigInt(i));}
for(let n=0;n<40;n++){const effective=k=>2n**BigInt(k)+(-2n)**BigInt(k);check(effective(n)===0n||effective(n+1)===0n);check((effective(n)>effective(n+1)?effective(n):effective(n+1))>=2n**BigInt(n+1));}
console.log("161 signed gain checks; tied modes need a sliding window");
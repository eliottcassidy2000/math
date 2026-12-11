const cap=1000000,F=[0,1];while(F.at(-1)<=cap)F.push(F.at(-1)+F.at(-2));
const dp=new Uint16Array(cap+1);dp.fill(65535);dp[1]=0;
for(let n=1;n<=cap;n++)if(dp[n]<65535)for(let j=3;j<F.length&&n*F[j]<=cap;j++)dp[n*F[j]]=Math.min(dp[n*F[j]],dp[n]+j-1);
const ex=[6,12],finite=new Set(), Lucas=new Map([[1,1]]);
for(let n=2;n+1<F.length&&F[n-1]+F[n+1]<=cap;n++)Lucas.set(F[n-1]+F[n+1],n);
function solve(m){
 let W=0;
 for(let j=F.length-1;j>=5;j--)if(!ex.includes(j)){
  while(m%F[j]===0){m/=F[j];W+=j-1;}
 }
 let a=0,b=0;while(m%2===0){a++;m/=2;}while(m%3===0){b++;m/=3;}
 if(m!==1)return 65535;
 let t=Math.min(a>>2,b>>1);a-=4*t;b-=2*t;W+=11*t;
 t=Math.floor(a/3);a-=3*t;W+=5*t;
 return W+2*a+3*b;
}
let inMonoid=0;
for(let x=1;x<=cap;x++){
 const W=solve(x);
 // Greedy division may find a valid factorization of any number it accepts;
 // a rejecting greedy path cannot hide a valid one by primitive divisors.
 if(W!==dp[x])throw Error([x,W,dp[x]]);
 if(W<65535)inMonoid++;
 if(Lucas.has(x)&&W<65535)finite.add(x);
}
if([...finite].join(',')!=='1,3,4,18')throw Error('intersection');
console.log({inMonoid,intersection:[...finite]});

// Arbitrarily adaptive binary linear queries; masks encode zero, one, two already spent errors.
// The sign is x0*x1+x2*x3, optionally plus one radical variable. The search tests all nonzero linear queries.
function run(u,z,R){const n=1<<(2*u+z),all=(1n<<BigInt(n))-1n;let P=0n,L=Array(n).fill(0n);function par(x){let y=0;while(x){x&=x-1;y^=1}return y;}for(let x=0;x<n;x++){let v=z?(x>>(2*u))&1:0;for(let i=0;i<u;i++)v^=((x>>(2*i))&(x>>(2*i+1))&1);const b=1n<<BigInt(x);if(v)P|=b;for(let j=1;j<n;j++)if(par(x&j))L[j]|=b;}const N=all^P,M=Array.from({length:R+1},()=>new Map()),ny=BigInt(n);let nodes=0;
function go(A,B,C,r){const X=A|B|C;if(!(X&N)||!(X&P))return true;const a=A&N?2:B&N?1:0,b=A&P?2:B&P?1:0;if(r<=a+b)return false;const key=A|(B<<ny)|(C<<(2n*ny));const hit=M[r].get(key);if(hit!==undefined)return hit;nodes++;for(let j=1;j<n;j++){const Y=L[j],Z=all^Y;if(go(A&Z,(B&Z)|(A&Y),(C&Z)|(B&Y),r-1)&&go(A&Y,(B&Y)|(A&Z),(C&Y)|(B&Z),r-1)){M[r].set(key,true);return true;}}M[r].set(key,false);return false}
return [u,z,R,go(all,0n,0n,R),nodes];}
for(const [u,z,r,w] of [[2,0,8,false],[2,0,9,true],[2,1,8,false]]){const v=run(u,z,r);if(v[3]!==w)throw Error(JSON.stringify(v));console.log(v);}

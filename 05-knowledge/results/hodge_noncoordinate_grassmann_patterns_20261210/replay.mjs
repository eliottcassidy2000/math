const E=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
const w=(u,v)=>E.reduce((z,[i,j],k)=>z^((((u>>i&v>>j)^(u>>j&v>>i))&1)<<k),0);
const generators=[w(1,2),w(4,8),w(1|4,16)];
function rank(rows){const R=[];for(let z of rows){while(z){const h=31-Math.clz32(z);if(!R[h]){R[h]=z;break;}z^=R[h];}}return R.filter(Boolean).length;}
function symRank(x){const R=Array(6).fill(0);E.forEach(([i,j],k)=>{if(x>>k&1){R[i]^=1<<j;R[j]^=1<<i;}});return rank(R);}
function gram(a,b,c){return [a,b,c,a^b,a^c,b^c,a^b^c].map(symRank).sort().join("");}
function parity(x){let z=0;while(x){x&=x-1;z^=1;}return z;}
const D=new Set();
for(let u=1;u<64;u++)for(let v=1;v<64;v++)if(u!==v)D.add(w(u,v));
const invisible=[...D].filter(z=>generators.every(g=>!parity(z&g)));
const s=gram(...generators),coordinate=new Set();
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)for(let k=j+1;k<15;k++)coordinate.add(gram(1<<i,1<<j,1<<k));
if(D.size!==651||D.size-invisible.length!==512||rank(invisible)!==12||s!=="2224444"||coordinate.has(s))throw Error("unexpected Grassmann certificate");
console.log({s,coordinate:[...coordinate],flags:D.size-invisible.length,kernel:rank(invisible)});

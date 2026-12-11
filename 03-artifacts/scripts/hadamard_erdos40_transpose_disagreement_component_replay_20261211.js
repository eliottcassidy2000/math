const lhs=1000n**1000n;
const rhs=2n**292n*51n**51n*949n**949n;
if(!(lhs<rhs))throw Error("entropy");
if(!(2n*708n**2n>1000n**2n))throw Error("rate");
function oracle(m,x) {
 let rows=Array(m).fill(0),cols=Array(m).fill(0);
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)if(x>>BigInt(i*m+j)&1n){rows[i]++;cols[j]++;}
 return rows.every(z=>!(z&1))&&cols.every(z=>!(z&1));
}
function components(m,x){
 const p=Array.from({length:2*m},(_,i)=>i),active=new Set(),root=i=>p[i]===i?i:root(p[i]);
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)if(x>>BigInt(i*m+j)&1n){
   p[root(i)]=root(m+j);active.add(i);active.add(m+j);
 }
 return new Set([...active].map(root)).size;
}
let valid=0,max=0;
for(let x=0n;x<(1n<<16n);x++)if(oracle(4,x)){valid++;max=Math.max(max,components(4,x));}
if(valid!==512||max!==2)throw Error('parity test');
for(const m of [4,8,12,16]){
 let x=0n;for(let k=0;k<m;k+=2)for(let i=k;i<k+2;i++)for(let j=k;j<k+2;j++)x|=1n<<BigInt(i*m+j);
 if(!oracle(m,x)||components(m,x)!==m/2)throw Error('rectangle');
}
console.log({entropyCertificate:true,valid,max});

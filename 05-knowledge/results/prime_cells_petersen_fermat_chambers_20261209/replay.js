
const eq=(x,y)=>{if(x!==y)throw Error(x+" != "+y)};
const I=[1,0,0,0,1,0,0,0,1];
function product(a,b,n){return I.map((_,i)=>{let row=i-i%3,col=i%3;return ((a[row]*b[col]+a[row+1]*b[col+3]+a[row+2]*b[col+6])%n+n)%n})}
function audit(p,v,k,j){
 const t=p**v,n=p**k;
 const S=[[n-1,t%n,t%n,0,1,0,0,0,1],[0,1,0,1,0,0,0,0,1],[1,0,0,0,0,1,0,1,0]];
 const queue=[I], seen=new Set([I.join()]);
 for(const a of queue) for (const s of S){const b=product(a,s,n), id=b.join();if(!seen.has(id)){seen.add(id);queue.push(b)}}
 function order(i,j){const b=product(S[i],S[j],n);let a=b,h=1;while(a.join()!==I.join()){a=product(a,b,n);++h}return h}
 eq(queue.length,48*p**(3*j));eq(order(0,1),4*p**j);eq(order(0,2),2);eq(order(1,2),3);
 return [p,v,k,queue.length,1+p**(2*j)*(2*p**j-3)]
}
const groups=[[3,1,1,0],[3,1,2,1],[3,1,3,2],[5,1,2,1],[2,2,3,0],[2,2,4,1],[2,2,5,2]].map(x=>audit(...x));
const arcs=[];for(let i=0;i<6;i++)for(let j=i+2;j<6;j++)arcs.push([i,j]);
const table=[6,8,2,0,7,4,9,5,1];
function paths(mask){let forward=Array.from({length:6},()=>Array(6).fill(false));for(let i=0;i<5;i++)forward[i][i+1]=true;for(let i=0;i<10;i++){const [a,b]=arcs[i];if(mask>>i&1)forward[b][a]=true;else forward[a][b]=true}
 let total=0;function extend(v,used){if(used===63){total++;return}for(let j=0;j<6;j++)if(!(used>>j&1)&&forward[v][j])extend(j,used|1<<j)}
 for(let i=0;i<6;i++)extend(i,1<<i);return total
}
const signatures=new Set();
const P=[[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]];
const words=[];
for(const u of P)for(let s=0;s<8;s++){
 const [x,y,z]=u.map((a,i)=>s>>i&1?-a:a);const roots=[x,y,z,x-y,x+y,x-z,x+z,y-z,y+z];const bits=roots.map(a=>+(a>0));
 const m=bits.reduce((a,b,i)=>a^(b<<table[i]),9);
 eq(m>>3&1,1);
 const signature=[m,m^2,m^4].map(paths).join();
 signatures.add(signature);words.push(bits.join(""));
}
eq(signatures.size,48);
const edges=words.map(u=>words.filter(v=>[...u].filter((x,i)=>x!==v[i]).length===1).length);
for (const d of edges)eq(d,3);
console.log(JSON.stringify({groups,chambers:words.length,signatures:signatures.size,edges:edges.reduce((a,b)=>a+b,0)/2}));

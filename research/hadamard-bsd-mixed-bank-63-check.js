
const k=4,m=6,d=3,n=k+m, paths=[[0,5,1,4,2,3],[1,0,2,5,3,4],[2,1,3,0,4,5]];
const assign=[[1,2],[2,3],[1,3]],tri=[];
const pairs=Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
const key=(a,b)=>a<b?[a,b].join(","):[b,a].join(",");
const leaf=new Map(), ghost=[null,[],[],[]];
paths.forEach((p,t)=>{
 for(let i=1;i<p.length;i++){const s=key(p[i-1],p[i]);if(leaf.has(s))throw Error("cycle overlap");leaf.set(s,assign[t]);}
 for(const b of assign[t])ghost[b].push(p[0],p.at(-1));
});
for(const [i,j] of pairs.filter(([a,b])=>b<m)){
 const roots=[0,...leaf.get(key(i,j))];
 for(const a of roots)tri.push([a,k+i,k+j]);
}
for(const [a,b] of pairs.filter(([u,v])=>v<k))for(const i of a===0?ghost[b].slice(0,3):[0,1,2])tri.push([a,b,k+i]);
const formats=pairs.filter(([a])=>a>0), D=formats.length, E=new Map(formats.map(([a,b],q)=>[key(a,b),1n<<BigInt(q)]));
const bits=tri.map(([a,b,c])=>(E.get(key(a,b))??0n)^(E.get(key(a,c))??0n)^(E.get(key(b,c))??0n));
if(bits.length!==63||new Set(bits).size!==63)throw Error("bad count");
let tested=0;
for(let i=0;i<bits.length;i++)for(let j=i+1;j<bits.length;j++){
 const basis=[];let rank=0;
 bits.forEach((x,t)=>{if(t===i||t===j)return; for(let l=D-1;l>=0;l--)if((x>>BigInt(l))&1n){if(basis[l])x^=basis[l];else{basis[l]=x;rank++;break;}}});
 if(rank!==D)throw Error([i,j,rank]);tested++;
}
console.log({queries:bits.length,rank:D,tested});

// Run using Node.js.
function T(n,mask){const A=Array.from({length:n},()=>Array(n));let b=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]===undefined){const v=(mask>>>b++)&1;A[i][j]=v;A[j][i]=1-v;A[n-1-j][n-1-i]=v;A[n-1-i][n-1-j]=1-v;}return A;}
const key=z=>{const i=z.indexOf(Math.min(...z));return z.slice(i).concat(z.slice(0,i)).join(',');}
function run(){let tests=0,configs=0,frust=null,collision=null;
for(let n=3;n<=7;n++){const by=new Map;for(let mask=0;mask<2**((n*(n-1)/2+Math.floor(n/2))/2);mask++){const A=T(n,mask), cs=[];function paths(L,m){const u=L.at(-1),s=L[0];if(L.length>=3&&L.length%2&&A[u][s])cs.push({L,m,k:key(L)});for(let v=s+1;v<n;v++)if(!(m>>v&1)&&A[u][v])paths([...L,v],m|(1<<v));}for(let i=0;i<n;i++)paths([i],1<<i);const lookup=new Map(cs.map((c,i)=>[c.k,i]));const Or=[];for(let i=0;i<cs.length;i++){const c=cs[i],j=lookup.get(key(c.L.map(v=>n-1-v).reverse()));if(j<i)continue;let id=Or.length;Or.push([c,cs[j],i===j]);c.id=id;cs[j].id=id;}
const sizes=[0,0,0],groups=new Map;let pairs=0,fixedtrip=0,cycles=0,alpha=Array(6).fill(0);
function pack(j,m,L){cycles+=2**L.length;const v=L.map(c=>c.id).sort((a,b)=>a-b).join(',');const old=groups.get(v);if(old)old[1]++;else groups.set(v,[L,1]);if(L.length===2)pairs++;if(L.length===3){const os=L.map(c=>c.id);if(new Set(os).size===2&&os.some(i=>Or[i][2]))fixedtrip++;}for(let i=j;i<cs.length;i++)if(!(m&cs[i].m))pack(i+1,m|cs[i].m,[...L,cs[i]]);}
pack(0,0,[]);
for(const [c,d,f] of Or)sizes[f?0:(c.m&d.m)?1:2]++;
const relate=(i,j)=>{const [a,b]=Or[i],[c,d]=Or[j];const eq=!(a.m&c.m),ne=!(a.m&d.m);return eq?(ne?2:0):(ne?1:-1);};
for(const [_,[L,k]] of groups){const mul=new Map;for(const c of L)mul.set(c.id,1+(mul.get(c.id)??0));const U=[...mul].filter(([i,m])=>m===1&&!Or[i][2]).map(([i])=>i);const phase=new Map;let cc=0;for(const i of U){if(phase.has(i))continue;cc++;phase.set(i,0);let Q=[i];while(Q.length){let j=Q.pop();for(const h of U){if(h===j)continue;const v=relate(j,h);if(v<0)throw Error('conflict');if(v===2)continue;let b=phase.get(j)^v;if(phase.has(h)){if(phase.get(h)!==b)throw Error('frustration in real packing');}else{phase.set(h,b);Q.push(h);}}}}
if(k!==2**cc)throw Error('assignment count');configs++;}
if(!frust){const ids=Or.map((_,i)=>i).filter(i=>!Or[i][2]);outer:for(let l=0;l<ids.length;l++)for(let m=l+1;m<ids.length;m++){const i=ids[l],j=ids[m],a=relate(i,j);if(a<0||a>1)continue;for(let o=m+1;o<ids.length;o++){const k=ids[o],b=relate(i,k),c=relate(j,k);if(b<0||b>1||c<0||c>1||!(a^b^c))continue;frust={n,mask,orbits:[i,j,k].map(q=>Or[q].slice(0,2).map(c=>c.L)),signs:[a,b,c]};break outer;}}}
const D=Array.from({length:1<<n},()=>Array(n).fill(0));for(let i=0;i<n;i++)D[1<<i][i]=1;for(let m=1;m<1<<n;m++)for(let i=0;i<n;i++)if(D[m][i])for(let j=0;j<n;j++)if(!(m>>j&1)&&A[i][j])D[m|1<<j][j]+=D[m][i];const hp=D.at(-1).reduce((x,y)=>x+y,0);if(hp!==cycles)throw Error('count');
const label=[...sizes,(pairs-sizes[2])/2,fixedtrip].join(',');if(!collision&&by.has(label)&&((by.get(label).hp-hp)%32!==0))collision={n,label,first:by.get(label),second:{mask,hp}};else if(!by.has(label))by.set(label,{mask,hp});tests++;
}}return {tests,configs,frust,collision};}

console.log(run()); // {"tests":4692,"configs":112134,"frust":null,"collision":null}

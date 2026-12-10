function hand(A){
  const n=A.length,S=1<<n,end=Array.from({length:S},()=>new Uint32Array(n)),start=Array.from({length:S},()=>new Uint32Array(n));
  const E=new Uint32Array(S),I=new Uint32Array(S);
  for(let s=1;s<S;s++)for(let v=0;v<n;v++)if(s>>v&1){
    const t=s^(1<<v);
    if(!t){end[s][v]=start[s][v]=1;}
    else for(let z=0;z<n;z++)if(t>>z&1){
      if(A[z]>>v&1)end[s][v]+=end[t][z];
      if(A[v]>>z&1)start[s][v]+=start[t][z];
    }
    if(end[s][v])E[s]|=1<<v;if(start[s][v])I[s]|=1<<v;
  }
  return {end,start,E,I,h:n?end[S-1].reduce((a,b)=>a+b,0):1};
}
function core(sizes){const n=sizes.reduce((a,b)=>a+b,0),A=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)A[i]|=1<<j;
  for(let o=0,i=0;i<sizes.length;o+=sizes[i++])if(sizes[i]>1){const t=o+sizes[i]-1;A[o]^=1<<t;A[t]|=1<<o;}
  return A;
}
const strong5={};for(let b=0;b<1024;b++){
  let A=Array(5).fill(0),i=0;
  for(let u=0;u<5;u++)for(let v=u+1;v<5;v++){if(b>>i&1)A[v]|=1<<u;else A[u]|=1<<v;i++;}
  if(A.some((_,r)=>{let s=1<<r,q=0;while(q!==s){q=s;for(let j=0;j<5;j++)if(s>>j&1)s|=A[j];}return s!==31;}))continue;
  const h=hand(A).h;strong5[h]=(strong5[h]||0)+1;
}
if(Math.min(...Object.keys(strong5).map(Number))!==9)throw Error("strong five");
const tables=Array.from({length:17},()=>new Map());
let words=0,feasible=0;
const sum=(row,m)=>{let z=0;for(;m;m&=m-1)z+=row[31-Math.clz32(m&-m)];return z;};
for(let r=1;r<=5;r++)for(let type of [1,3,4])for(let slot=0;slot<(type===1?1:r);slot++){
  const sizes=Array(r).fill(1);sizes[slot]=type;const A=core(sizes),m=A.length,all=(1<<m)-1;
  const {end,start,E,I,h}=hand(A);
  const first=(1<<sizes[0])-1,last=all^((1<<(m-sizes.at(-1)))-1);
  for(let a=0;a<=all;a++)for(let b=0;b<=all;b++){
    if((a&first)===first&&(b&first)===0)continue;
    if((a&last)===0&&(b&last)===last)continue;
    words++;
    let F=false;
    for(let s=0;s<=all;s++){let t=all^s;if((s===0||(E[s]&a))&&(t===0||(I[t]&b))){F=true;break;}}
    if(F)continue;
    let R=0;
    for(let s=0;s<=all;s++){
      let t=all^s;
      R+=(s===0?1:sum(end[s],s&~b))*(t===0?1:sum(start[t],t&~a));
      if(R>16)break;
    }
    if(R>16)continue;
    if(R<2*h||R%2)throw Error("bad gain");
    feasible++;
    const G=A.slice();G.push(1<<(m+1),0);
    for(let i=0;i<m;i++){
      const q=1<<i;if(a&q)G[i]|=1<<m;else G[m]|=q;
      if(b&q)G[m+1]|=q;else G[i]|=1<<(m+1);
    }
    const H=hand(G).h;tables[R].set(H,{sizes,a,b});
  }
}
const report={words,feasible,core:{},global:{}};
for(let g=2;g<=16;g+=2){
  const all=new Set();
  report.core[g]=[...tables[g].keys()].sort((a,b)=>a-b);
  for(const d of [1,3,5])if(g%d===0)for(const h of tables[g/d].keys())all.add(d*h);
  report.global[g]=[...all].sort((a,b)=>a-b);
}
const expected=[[1],[1,9],[3],[1],[5,15],[3,5,27],[5],[1,27]];
if(JSON.stringify(Object.values(report.global))!==JSON.stringify(expected)||feasible!==24||words!==327423)throw Error("census discrepancy");
console.log(report);

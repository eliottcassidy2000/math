// Compare exhaustive permutation averages with exact rational Fourier-sector energies.
const types=[[1,1,1,1,1],[2,2],[3,3],[2,2,3,3],[4,4],[1,1,2,2,3],[3],[4]];
const next=(a,d)=>Array.from({length:d},(_,j)=>a+j);
function perms(a){if(!a.length)return [[]];return a.flatMap((v,k)=>perms(a.filter((_,i)=>i!==k)).map(t=>[v,...t]));}
function prod(lists){let a=[[]];for(const L of lists)a=a.flatMap(v=>L.map(w=>[...v,...(Array.isArray(w)?w:[w])]));return a;}
let seed=1973;
const bit=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed>>>31;};
let probes=0,gauges=0;
for(const F of types){
  let m=0;const groups={};
  for(const d of F){(groups[d]??=[]).push(next(m,d));m+=d;}
  const by=Object.entries(groups).map(([d,c])=>[+d,c]);
  const GS=prod(by.map(([d,c])=>perms(c.map((_,i)=>i)).flatMap(p=>prod(c.map(()=>next(0,d))).map(sh=>c.flatMap((row,k)=>row.map((_,j)=>c[p[k]][(j+sh[k])%d]))))));
  if(by.flatMap(([,c])=>c.flat()).join(",")!==next(0,m).join(","))throw Error("test assumes ordered groups");
  const sectors=[];
  const sc=120;
  // Projectors for conjugate characters have the same squared energy on real data.
  const cos2={2:[2,-2],3:[2,-1,-1],4:[2,0,-2,0]};
  function add(d,c,j){
    const K=Array.from({length:m},()=>Array(m).fill(0)),b=c.length;
    if(!j){for(const r of c)for(const i of r)for(const k of r)K[i][k]+=sc/d;for(const i of c.flat())for(const k of c.flat())K[i][k]-=sc/(d*b);}
    else for(const r of c)for(let i=0;i<d;i++)for(let k=0;k<d;k++)K[r[i]][r[k]]=sc*cos2[d][(j*(i-k+d))%d]/(2*d);
    sectors.push([j?b:b-1,K]);
  }
  for(const [d,c] of by){if(c.length>1)add(d,c,0);for(let j=1;j<d;j++)add(d,c,j);}
  const energy=(A,K)=>A.reduce((v,r)=>v+r.reduce((u,x,i)=>u+x*r.reduce((w,y,k)=>w+K[i][k]*y,0),0),0);
  const want=sectors.reduce((s,[d])=>s+d*d,0);
  for(const p of [2,3,5,7]){
    const piv=new Map();
    for(const x of GS){
      const v=Array(m*m).fill(0);
      for(let i=0;i<m;i++){v[i*m+x[i]]=(v[i*m+x[i]]+1)%p;v[i*m+i]=(v[i*m+i]+p-1)%p;}
      for(let j=0;j<v.length;j++)if(v[j]){
        if(piv.has(j)){const u=piv.get(j),c=v[j];for(let k=j;k<v.length;k++)v[k]=(v[k]+p-c*u[k]%p)%p;}
        else {const c=v[j],inv=next(1,p-1).find(i=>i*c%p===1);for(let k=j;k<v.length;k++)v[k]=v[k]*inv%p;piv.set(j,v);break;}
      }
    }
    if(piv.size!==want)throw Error(JSON.stringify({F,p,actual:piv.size,want}));
  }
  for(let test=0;test<96;test++){
    const A=Array.from({length:2},()=>next(0,m).map(bit));
    const Bt=Array.from({length:3},()=>next(0,m).map(bit));
    const sums=Array(6).fill(0);let squares=0;
    for(const P of GS){
      let j=0;
      for(const r of A)for(const v of Bt){
        const p=r.reduce((s,x,i)=>s+x*v[P[i]],0);sums[j++]+=p;squares+=p*p;
      }
    }
    const varNum=squares*GS.length-sums.reduce((t,x)=>t+x*x,0);
    const expected=sectors.reduce((t,[d,K])=>t+60/d*energy(A,K)*energy(Bt,K),0);
    if(BigInt(varNum)*BigInt(60*sc*sc)!==BigInt(expected)*BigInt(GS.length)**2n)throw Error(JSON.stringify({F,test,varNum,expected}));
    probes++;gauges+=GS.length;
  }
}
console.log({types:types.length,probes,gauges});

/* node replay.js */
const N=6000;
const T=Array.from({length:4},()=>[]), all=[];
for(let u=1;;u++){const v=(u**3-u)/6;if(v>N)break;T[u&3].push(v);all.push(v);}
function residues([a,b,c,d]){return [(a+b+c+d)&3,(a+b-c-d)&3,(a-b+c-d)&3,(a-b-c+d)&3];}
function type(v){const r=residues(v);return r[0]&1?r[0]+":*":r[0]+":"+r.slice(1).filter(x=>x===2).length;}
const types=["0:0","0:2","2:1","2:3","1:*","3:*"];
const F=types.map(()=>new Uint8Array(N+1));
const orbits=Object.fromEntries(types.map(t=>[t,new Set()]));
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let d=0;d<4;d++){
 const v=[a,b,c,d];orbits[type(v)].add(residues(v).join(","));
}
const sizes=types.map(t=>orbits[t].size);
if(sizes.join(",")!=="1,3,3,1,4,4")throw Error("residue sizes");
for(let a=0;a<4;a++)for(let b=a;b<4;b++)for(let c=b;c<4;c++)for(let d=c;d<4;d++){
 const v=[a,b,c,d],k=types.indexOf(type(v));let b0=new Uint8Array(N+1);
 b0[0]=1;
 for(const t of v){const q=new Uint8Array(N+1);for(const x of T[t])for(let i=0;i+x<=N;i++)if(b0[i])q[i+x]=1;b0=q;}
 for(const x of all)for(let i=0;i+x<=N;i++)if(b0[i])F[k][i+x]=1;
}
const counts=F.map(a=>a.slice(1).reduce((s,v)=>s+v,0));
if(counts.join(",")!=="5767,5970,5972,5830,5992,5990")throw Error("six chart coverage");
for(let n=1;n<=N;n++)if(!F[4][n]&&!F[5][n])throw Error("odd charts miss "+n);
for(let m=3;m<=7;m++)for(let a=-2;a<=2;a++)for(let b=-2;b<=2;b++)for(let c=-2;c<=2;c++){
 const u=[m+a+b+c,m+a-b-c,m-a+b-c,m-a-b+c];
 const tst=u.reduce((s,x)=>s+(x**3-x)/6,0);
 const expected=4*(m**3-m)/6+2*m*(a*a+b*b+c*c)+4*a*b*c;
 if(tst!==expected)throw Error("tetrahedral Walsh transform");
}
console.log({sizes,counts,oddShoreUnion:N});

const run = (rounds,moduli,goodReps) => {
const q=[[1,2,0,0],[1,-2,0,0],[1,0,2,0],[1,0,-2,0],[1,0,0,2],[1,0,0,-2],[1,1,0,0],[1,0,1,0]];
const mod=(x,n)=>(x%n+n)%n;
const L=moduli.map(([p,m])=>{
  let a,b;
  outer:for(let x=0;x<m;x++)for(let y=0;y<m;y++)if((x*x+y*y+1)%m===0){a=x;b=y;break outer;}
  const inv=[];for(let x=1;x<m;x++)for(let y=1;y<m;y++)if(x*y%m===1)inv[x]=y;
  const pt=(x,y)=>{x=mod(x,m);y=mod(y,m);return y%p?mod(x*inv[y],m):x%p?m+mod(y*inv[x],m)/p:-1;};
  const mat=([w,x,y,z])=>[w+a*y+b*z,x+b*y-a*z,-x+b*y-a*z,w-a*y-b*z];
  const d=m+m/p;
  const table=q.map(g=>{const [a,b,c,e]=mat(g);return Array.from({length:d},(_,v)=>{const x=v<m?v:1,y=v<m?1:(v-m)*p;return pt(a*x+b*y,c*x+e*y);});});
  return {d,table,image(x){const [a,b,c,d]=mat(x),i=pt(a,c),j=pt(b,d);if(i<0&&j<0||i>=0&&j>=0&&i!==j)throw Error('bad image');return Math.max(i,j);}};
});
const N=L.reduce((a,{d})=>a*d,1), move=new Int32Array(8*N);
for(let v=0;v<N;v++){let w=v,k=1;for(const {d,table} of L){const t=w%d;w=(w-t)/d;for(let j=0;j<8;j++)move[8*v+j]+=k*table[j][t];k*=d;}}
const g=new Uint8Array(N);
function perm(a,j,f){if(a.length===j){f(a);return;}for(let i=j;i<a.length;i++){[a[i],a[j]]=[a[j],a[i]];perm(a,j+1,f);[a[i],a[j]]=[a[j],a[i]];}}
for(const x of goodReps)perm(x,0,z=>{for(let m=0;m<16;m++){const a=z.map((u,i)=>m>>i&1?-u:u);let v=0,k=1;for(const {d,image} of L){v+=k*image(a);k*=d;}g[v]=1;}});
const rot=[[0,1,4,5,3,2],[5,4,2,3,0,1]];
const good=g.reduce((a,b)=>a+b);
for(let v=0;v<N;v++)for(let i=0;i<6;i++){
 const w=move[8*v+i];if(move[8*w+(i^1)]!==v)throw Error('inverse');
 for(let r=0;r<2;r++){const y=move[8*v+6+r];if(g[y]!==g[v]||move[8*w+6+r]!==move[8*y+rot[r][i]])throw Error('action');}
}
const orb=new Int32Array(6*N).fill(-1),rep=[];
for(let s=0;s<orb.length;s++)if(orb[s]<0){const id=rep.length,w=[s];orb[s]=id;rep.push(s);for(let i=0;i<w.length;i++){const a=w[i],e=a%6,v=(a-e)/6;for(let r=0;r<2;r++){const u=6*move[8*v+6+r]+rot[r][e];if(orb[u]<0){orb[u]=id;w.push(u);}else if(orb[u]!==id)throw Error('orbit');}}}
const ar=new Int32Array(5*rep.length);
const scale=2**49;
let now=new Float64Array(rep.length),next=new Float64Array(rep.length);
for(let j=0;j<rep.length;j++){const t=rep[j],e=t%6,v=(t-e)/6;if(g[v]){ar[5*j]=-1;continue;}now[j]=scale;let k=5*j;for(let i=0;i<6;i++)if(i!==e)ar[k++]=orb[6*move[8*v+i]+(i^1)];}
const out=[];
for(let s=1;s<=rounds;s++){
 let mn=scale,mx=0;
 for(let j=0,k=0;j<rep.length;j++,k+=5){if(ar[k]<0)continue;const d=Math.trunc((now[ar[k]]+now[ar[k+1]]+now[ar[k+2]]+now[ar[k+3]]+now[ar[k+4]]+4)/5);next[j]=d;mn=Math.min(mn,d);mx=Math.max(mx,d);}
 if(s===10||s===100||s%500===0||s===rounds){
  const S=BigInt(scale);let h=0;
  for(let j=0;j<rep.length;j++){if(!now[j])continue;const z=Number((BigInt(next[j])*S+BigInt(now[j])-1n)/BigInt(now[j]));h=Math.max(h,z);}
  out.push({s,mn,mx,h,scale,gamma:-Math.log(h/scale)/Math.log(5)});
 }
 [now,next]=[next,now];
}
return {N,good,orbits:rep.length,out};
};

const configs=[
  [[[3,3],[7,7],[11,11],[19,19],[97,97]],[[50,192,385,488],[52,192,386,487],[100,342,385,388],[194,197,342,482]], [752640,192,188160,562808040173489,417764713197128]],
  [[[3,3],[7,7],[11,11],[23,23],[109,109]],[[30,82,278,703],[30,256,365,616],[109,128,414,616],[218,289,414,526]], [1013760,192,253440,562843247467151,442127377107856]]
];
for(const [moduli,reps,expected] of configs){
  const {N,good,orbits,out}=run(100,moduli,reps);
  const {h,mn}=out.at(-1);
  const actual=[N,good,orbits,h,mn];
  if(actual.some((v,i)=>v!==expected[i]))throw Error('graph certificate mismatch');
  console.log(actual);
}
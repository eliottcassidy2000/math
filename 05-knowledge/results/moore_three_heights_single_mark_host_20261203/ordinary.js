'use strict';

const assert=(v,m)=>{if(!v)throw Error(m)};
function H(A){
 const n=A.length, full=(1<<n)-1, M=new Map();
 function go(mask,last){
  if(mask===full)return 1;
  const key=mask*n+last;if(M.has(key))return M.get(key);
  let z=0;
  for(let a=A[last]&~mask;a;){
   const b=a&-a;a^=b;z+=go(mask|b,31-Math.clz32(b));
  }
  M.set(key,z);return z;
 }
 let h=0;for(let i=0;i<n;i++)h+=go(1<<i,i);return h;
}
function apply(A,arcs,k){const B=A.slice();for(const [i,[u,v]] of arcs.entries())if((k>>i)&1){B[u]^=1<<v;B[v]^=1<<u;}return B;}
const boards=[
[[524286,1048572,1048568,524272,1048416,1048512,1048448,524048,523776,523264,1046528,520192,1040384,1032192,1015808,983040,393216,262144,524288,199561],[[4,5],[4,8]],[376917,280955,593861,377001]],
[[524286,1048572,1048568,1048560,524000,524224,1048448,524032,1048080,523264,522240,1044480,516096,507904,491520,458752,393216,262144,524288,259761],[[5,8],[6,8]],[376973,448605,378549,377001]]
];
for(const [A,p,expected] of boards){
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)assert(((A[i]>>>j)&1)+((A[j]>>>i)&1)===1,"tournament");
 const corner=expected.map((_,i)=>H(apply(A,p,i)));
 assert(String(corner)===String(expected),"physical square");
 console.log({p,corner,mixed:corner[3]-corner[2]-corner[1]+corner[0]});
}

{

const H=(A)=>{
 const n=A.length,N=1<<n,F=N-1,U=new Uint32Array(n*N);
 for(let u=0;u<n;u++)U[(1<<u)*n+u]=1;
 for(let m=1;m<F;m++){
  let a=m;const z=m*n;
  while(a){const b=a&-a;a^=b;const i=31-Math.clz32(b),h=U[z+i];if(!h)continue;
   let e=A[i]&~m;while(e){const f=e&-e;e^=f;U[n*(m|f)+31-Math.clz32(f)]+=h;}
  }
 }
 let z=0;for(let u=0;u<n;u++)z+=U[F*n+u];return z;
};
const Q=[
[[65534,130844,65352,131024,131044,131022,130946,65286,65024,130048,63488,61440,122880,114688,98304,65536,3461],[[2,5],[2,7],[3,5],[6,16]]],
[[65534,130844,65512,131056,131044,131010,65410,65282,65024,130048,63488,61440,122880,114688,98304,65536,3525],[[1,3],[3,16],[4,16]]]
];
for(const [A,P] of Q){
 const h=[]; const f=(1<<P.length)-1;
 for(let m=0;m<=f;m++){const B=A.slice();for(let i=0;i<P.length;i++)if(m&(1<<i)){const [u,v]=P[i];B[u]^=1<<v;B[v]^=1<<u;}h.push(H(B));}
 let best=null,walks=0;
 function dfs(m,used,w){
  if(m===f){
   const lower=Math.min(h[0],h[f]),upper=Math.max(h[0],h[f]);const away=Math.max(...w.map(z=>Math.max(0,lower-z,z-upper)));
   if(w.every((z,i)=>i===0||z>=w[i-1]))walks++;
   if(!best||away<best.away)best={away,used,w};return;
  }
  for(let i=0;i<P.length;i++)if(!(m&(1<<i)))dfs(m|(1<<i),used.concat(i),w.concat(h[m|(1<<i)]));
 }
 dfs(0,[],[h[0]]);console.log({h,best,walks});
}

}

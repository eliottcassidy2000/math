const assert=require('node:assert/strict');
const Q=32,V=Q**3,J=[7,11,13,14,15];
const xyz=h=>[(h>>10)&31,(h>>5)&31,h&31];
function makeTable(){
  const seed=[...Array(Q)].map((_,z)=>[z,z*z%Q,z*z*z%Q,1<<(z%4)]);
  let tab=new Uint8Array(16*V);tab[0]=1;
  for(let i=0;i<8;i++){
    const a=new Uint8Array(16*V);
    for(let j=0;j<tab.length;j++)if(tab[j]){
      const m=j>>>15,[x,y,z]=xyz(j);
      for(const [u,v,w,bit] of seed)a[((m|bit)<<15)|(((x+u)&31)<<10)|(((y+v)&31)<<5)|((z+w)&31)]=1;
    }
    tab=a;
  }
  let mixed=0, smooth=[];
  const keys=[3,6,9,12,...J];
  for(let h=0;h<V;h++){
    const a=keys.some(m=>tab[(m<<15)|h]),b=J.some(m=>tab[(m<<15)|h]);
    assert.equal(a,b,h);
    if(a)mixed++;
    if(b)smooth.push(xyz(h).map(BigInt));
  }
  assert.equal(mixed,7168);
  return smooth;
}
const mod=(x,m)=>((x%m)+m)%m;
const cong=(x,a)=>mod(x,1n<<BigInt(a))===0n;
const table=makeTable();
function sat(Z,W,U,A,B,C){
  if(A===0)return true; // A >= B >= C throughout.
  if(table.some(([z,w,u])=>cong(z-Z,Math.min(A,5))&&cong(w-W,Math.min(B,5))&&cong(u-U,Math.min(C,5))))return true;
  for(const b of [0n,1n]){
    const f=Z-8n*b;
    if(!cong(f,1))continue;const z=f/2n;
    const g=W-4n*b*z-8n*b*b;
    if(!cong(g,Math.min(2,B)))continue;const w=B<=2?0n:g/4n;
    const h=U-12n*b*w-6n*b*b*z-8n*b*b*b;
    if(!cong(h,Math.min(3,C)))continue;const u=C<=3?0n:h/8n;
    if(sat(z,w,u,A-1,Math.max(0,B-2),Math.max(0,C-3)))return true;
  }
  return false;
}
function moments(v){
  const s=v.reduce((a,b)=>a+b,0n),Z=-4n-s;
  const W=-2n-Z-v.reduce((a,b)=>a+b*b,0n);
  const G=-(8n+6n*Z+12n*W);
  if(s%4n!==0n||G%8n!==0n)return null;
  const U=G/8n-v.reduce((a,b)=>a+b**3n,0n);
  return U%2n===0n?[Z,W,U]:null;
}
function depth(v,e){
  const z=moments(v);if(!z)return null;
  let lo=3*e+3,hi=4*e+4;
  assert(sat(...z,lo-e-1,lo-2*e-2,lo-3*e-3));
  while(lo+1<hi){
    const L=(hi+lo)>>1;
    if(sat(...z,L-e-1,L-2*e-2,L-3*e-3))lo=L;else hi=L;
  }
  return lo;
}
for(let e=1;e<=12;e++){
  assert.equal(depth([4n],e),4*e+3); // one deeper normalized entry 2 v = 8
  assert.equal(depth([-2n,1n,1n],e),3*e+4);
}
const samples=new Map();for(let e=1;e<=5;e++)for(let i=-4;i<=4;i++)for(let j=-4;j<=4;j++)for(let l=-4;l<=4;l++){
  const d=depth([BigInt(i),BigInt(j),BigInt(l)],e);
  if(d!==null)samples.set(d-3*e,(samples.get(d-3*e)||0)+1);
}
console.log({table:table.length, exactExamples:24, samples:[...samples]});

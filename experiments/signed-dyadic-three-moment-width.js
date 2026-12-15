const assert=require('node:assert/strict');
const mod=(x,n)=>((x%n)+n)%n;
const label=(z,w,u)=>((mod(z,4)<<7)|(mod(w,8)<<4)|mod(2*u-w,16));
const coords=k=>[(k>>7)&3,(k>>4)&7,k&15];
const marks=new Set([7,11,13,14,15]);
function labels(p,q) {
  let states=new Map([[0,[]]]);
  for(const eps of [...Array(p).fill(1),...Array(q).fill(-1)]){
    const next=new Map();
    for(const [j,seed] of states){
      const [z,w,k]=coords(j>>4),m=j&15;
      for(let r=0;r<4;r++){
        const s=((mod(z+eps*r,4)<<7)|(mod(w+eps*r*r,8)<<4)|mod(k+eps*(2*r**3-r*r),16))<<4|m|(1<<r);
        if(!next.has(s))next.set(s,[...seed,r]);
      }
    }
    states=next;
  }
  const all=new Set([...states].map(([x])=>x>>4)),smooth=new Map();
  for(const [j,r] of states)if(marks.has(j&15))smooth.set(j>>4,r);
  return {all,smooth};
}
const H=new Set();
for(let z=0;z<4;z++)for(let w=z%2;w<8;w+=2)for(let u=z%2;u<8;u+=2)H.add(label(z,w,u));
assert.equal(H.size,64);
for(const N of [6,7,8,9]){
  let stats=[];
  for(let p=0;p<=N;p++){
    const {all,smooth}=labels(p,N-p);stats.push([all.size,smooth.size]);
    for(const [k,seed] of smooth){
      const S=j=>seed.reduce((a,r,i)=>a+(i<p?1:-1)*r**j,0);
      assert.equal(label(S(1),S(2),S(3)),k);
    }
    if(N===7&&0<p&&p<N||N===9)for(const k of H)assert(smooth.has(k));
  }
  console.log({N,stats});
}
for(const [p,missing] of [[0,[0,4,2]],[1,[0,2,0]],[2,[1,3,1]],[3,[0,0,2]]]){
  assert(!labels(p,6-p).all.has(label(...missing)));
}
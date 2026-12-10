// Exact control for the shared reserve-column coupling (binary Habiro padding).
// Run: node 04-computation/experiments/habiro_padding_joint_flags_20261210.js
"use strict";
function check(b, msg) { if (!b) throw Error(msg); }
function mark(x,y,ms) {
  return ms.reduce((s,m,j)=>s|((((x|y)&m)===0?1:0)<<j),0);
}
const fixtures=[
  {d:2,x:[0,0,2,1,3],ms:[1,3]},
  {d:3,x:[0,1,4,2,3,6],ms:[3,6]}
];
let boards=0, settings=0, cells=0, momentTests=0;
for(const {d,x,ms} of fixtures) {
  const Q=1<<d, n=x.length, C=[],D=[];
  x.forEach((v,i)=>(ms.some(m=>(m&v)===0)?C:D).push(i));
  const cross=C.flatMap(i=>D.map(j=>[i,j]));
  const inner=C.flatMap((i,h)=>C.slice(h+1).map(j=>[i,j]));
  const msize=1<<ms.length, num=msize**C.length;
  const expected=Array(num).fill(0);
  for(let u=0;u<Q**C.length;u++) {
    let t=u, id=0;
    for(const i of C) { id=msize*id+mark(x[i],t%Q,ms); t=Math.floor(t/Q); }
    expected[id]++;
  }
  for(let subset=0;subset<msize;subset++) {
    let union=0, got=0;
    for(let j=0;j<ms.length;j++) if((subset>>j)&1) union|=ms[j];
    for(let u=0;u<Q;u++) for(let v=0;v<Q;v++) {
      if((mark(u,v,ms)&subset)===subset) got++;
    }
    let c=0;
    for(let j=0;j<d;j++) c+=(union>>j)&1;
    check(got*4**c===Q**2,"joint intersection rank count");
    momentTests++;
  }
  for(let signs=0;signs<(1<<n);signs++) {
    const a=(i,j)=>((signs>>i)&(signs>>j)&1);
    for(let ins=0;ins<(1<<inner.length);ins++) {
      settings++;
      const cnt=Array(num).fill(0), base=Array(n).fill(0);
      inner.forEach(([i,j],h)=>{
        const b=(ins>>h)&1;
        if(b) base[i]^=x[j];
        if(b^a(i,j)) base[j]^=x[i];
      });
      for(let word=0;word<(1<<cross.length);word++) {
        boards++;
        const y=base.slice();
        cross.forEach(([i,j],k)=>{
          const b=((word>>k)&1)^(i>j?a(i,j):0);
          if(b) y[i]^=x[j];
        });
        let id=0;
        for(const i of C) id=msize*id+mark(x[i],y[i],ms);
        cnt[id]++;
      }
      for(let i=0;i<num;i++) {
        check(cnt[i]*Q**C.length===expected[i]*2**cross.length,
              "wrong conditional joint mark count");
        cells++;
      }
    }
  }
}
console.log(JSON.stringify({boards,settings,cells,momentTests}));

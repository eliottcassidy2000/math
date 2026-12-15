function assert(x,msg) { if (!x) throw Error(msg); }
let count=0;
for(let n=7;n<=12;n++){
  const M=(1<<n)-1, S=x=>(x>>>1)|((x&1)<<(n-1)), D=x=>x^S(x);
  const parity=x=>{let s=0;while(x){s^=1;x&=x-1;}return s;};
  const face=(a,b,c)=>[a^S(a)^b,a^S(b)^c,b^S(S(a))^c,S(a^S(a)^b)];
  for(let j=0;j<3*n;j++){
    const e=[0,0,0];e[Math.floor(j/n)]=1<<(j%n);
    const f=face(...e);
    assert(f.reduce((a,b)=>a^b,0)===0,"tetra identity");
    assert(face(...e.map(D)).every((x,k)=>x===D(f[k])),"commutation");
    assert(parity(D(e[0]))===0,"cycle erasure");
  }
  let kernel=new Set();
  for(let f=0;f<=M;f++){
    const a=D(f),b=f^S(S(f)),c=f^S(S(S(f)));
    assert(face(a,b,c).every(x=>x===0)&&parity(a)===0,"gauge");
    kernel.add(a);
  }
  assert(kernel.size===(1<<(n-1)),"gauge count");
  for(let a=0;a<=M;a++){
    const b=a^S(a),c=a^S(a)^S(S(a));
    assert(face(a,b,c).every(x=>x===0),"local face kernel");
    assert(kernel.has(a)===(parity(a)===0),"global winding");
  }
  let row=Array.from({length:M+1},(_,x)=>x);
  for(let t=1;t<=n+1;t++){
    row=row.map(D);
    assert(new Set(row).size===(1<<(n-Math.min(t,n&-n))),"rank");
    count+=row.length;
  }
}
console.log("Verified "+count+" scalar time-state images plus strip gauge and tetrahedron basis identities.");

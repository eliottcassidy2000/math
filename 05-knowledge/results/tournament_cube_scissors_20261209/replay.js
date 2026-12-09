// Node.js, no dependencies. Bits reverse edges of increasing order.
const ok=(x,m)=>{if(!x)throw Error(m)};
const perms=a=>a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[v,...p])):[[]];
const P=perms([0,1,2,3]), E=['01','02','03','12','13','23'];
const chars=i=>[i>>2&1,i>>1&1,i&1], even=i=>chars(i).reduce((s,b)=>s+b,0)%2===0;
const dir=(a,b,t)=>Boolean((a<b) ^ (t>>E.indexOf([a,b].sort().join(''))&1));
const paths=t=>P.filter(p=>p.slice(1).every((v,i)=>dir(p[i],v,t)));
const degree=(p,a)=>p.filter(e=>e.includes(a)).length;
let faces=0,marked=0,atoms=0; let specific;
for(let f=0;f<64;f++){
  const free=E.map((_,i)=>i).filter(i=>f>>i&1); if(free.length!==3)continue;
  const all=free.map(i=>E[i]);
  for(let g=0;g<64;g++){
    if(f&g)continue;
    let A=[0,0], M=Array(16).fill(0), H=[];
    const host=k=>g|free.reduce((s,i,j)=>s|(chars(k)[j]<<i),0);
    for(let k=0;k<8;k++){
      const p=paths(host(k)); H.push(p.length); A[+!even(k)]+=p.length;
      for(const w of p){
        M[4*w[0]+w[3]]+=even(k)?1:-1;
        const order=w.slice(1).map((v,i)=>[w[i],v].sort().join(''));
        const j=all.findIndex(e=>!order.includes(e));
        const l=k^(j<0?7:1<<(2-j)), v=j<0?[...w].reverse():w;
        ok(even(l)!==even(k) && paths(host(l)).some(q=>q.join()==v.join()),'path transport');
        atoms++;
      }
    }
    ok(A[0]===A[1],'scalar balance');
    const corridor=[0,1,2,3].map(a=>degree(all,a)).sort().join()==='1,1,2,2';
    ok(M.filter(Boolean).length===(corridor?2:0),'marked support');
    if(corridor){ok(M.every((v,i)=>v===-M[4*(i%4)+(i>>2)])&&M.filter(Boolean).every(v=>Math.abs(v)===1),'marked orientation');marked++}
    if(all.join()==='01,02,23'&&g===0){ok(M[13]===1&&M[7]===-1,'named corridor');specific=H;}
    faces++;
  }
}
ok(faces===160&&marked===96&&specific.join()==='1,1,3,5,1,1,1,3','total');
console.log({faces,marked,atoms,specific});

// node bsd-winding-check.js
const pairs=[[0,1],[1,2],[2,0]];
let checked=0, counts={};
for(const p of [2,3,5]) {
  const maxA=p===5?2:3;
  for(let mask=0;mask<8;mask++) {
    let w=pairs.map((_,i)=>mask>>i&1?1:-1);
    const sum=w.reduce((a,b)=>a+b,0);
    for(let a=1;a<=maxA;a++) for(let b=1;b<=maxA;b++) for(let c=1;c<=maxA;c++) {
      const exps=[a,b,c], sort=exps.slice().sort((u,v)=>v-u);
      const v=sum%p===0?1:0; // abs(sum) in {1,3}
      const predicted=sort[0]+sort[1]+Math.max(sort[2]-v,0);
      const M=p**sort[0], mods=exps.map(e=>p**e);
      let ok=0;
      for(let x=0;x<M;x++) for(let y=0;y<M;y++) for(let t=0;t<M;t++) {
        if((x+w[0]*t)%mods[0]===0 &&
           (y-x+w[1]*t)%mods[1]===0 &&
           (-y+w[2]*t)%mods[2]===0) ok++;
      }
      if(ok!==M**3/p**predicted) throw [p,w,exps,ok,predicted];
      checked++;
      if(a===2&&b===2&&c===2&&p===3) counts[sum===3||sum===-3?"cyclic":"transitive"]=M**3/ok;
    }
  }
}
console.log({checked,counts});

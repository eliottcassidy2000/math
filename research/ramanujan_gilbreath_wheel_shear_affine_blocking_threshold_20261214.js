const result=(()=>{
const mod=(x,q)=>(x%q+q)%q;
const shears=(g,q)=>{let good=[];for(let c=0;c<q;c++){
  let S=new Set([0]),v=0;for(const a of g){v=mod(v+a+c,q);S.add(v);}if(S.size<q)good.push(c);
}return good;};
const edge=(g,right)=>{let a=g.slice(),w=[];for(;a.length;a=a.slice(1).map((v,i)=>Math.abs(v-a[i])))w.push(right?a[a.length-1]:a[0]);return w;};
const fold=(h,E)=>E.reduce((v,e)=>Math.abs(v-e),h);
let repair=0,translation=0;
for(const q of [3,5,7,11,13]){
  const sharp=[...Array(q-1).fill(q),...Array(q-1).fill(1)];
  if(shears(sharp,q).length)throw Error('sharp');
}
for(const q of [3,5])for(let w=0;w<=2*q-3;w++)for(let id=0;id<q**w;id++){
  let x=id;
  const g=Array.from({length:w},()=>{let a=x%q;x=Math.floor(x/q);return a;});
  if(!shears(g,q).length)throw Error('repair');
  repair++;
}
for(let w=1;w<=5;w++)for(let id=0;id<4**w;id++){
  let x=id;const g=Array.from({length:w},()=>{let a=x%4;x=Math.floor(x/4);return a+1;});
  for(const right of [false,true])for(let c=-Math.min(...g)+1;c<=3;c++){
    const E=edge(g,right),W=edge(g.map(x=>x+c),right);
    if(E.slice(1).join()!==W.slice(1).join())throw Error('tail');
    for(let h=Math.max(0,-c);h<=8;h++){if(fold(h,E)!==fold(h+c,W))throw Error('translation');translation++;}
  }
}
if(shears([1,1],3).join()!=='2'||fold(0,[1,0])!==fold(2,[1,0])||fold(0,[3,0])===fold(2,[3,0]))throw Error('normalization');
return {repair,translation};
})();
if(result.repair!==97696||result.translation!==104944)throw Error("incomplete replay");
console.log(result);

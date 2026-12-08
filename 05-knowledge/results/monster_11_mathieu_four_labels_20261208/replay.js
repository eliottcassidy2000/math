function perm(cs){
 const a=Array.from({length:12},(_,i)=>i);
 for(const c of cs)for(let j=0;j<c.length;j++)a[c[j]-1]=c[(j+1)%c.length]-1;
 return a
}
const g=[perm([[1,2,3,4,5,6,7,8,9,10,11]]),perm([[1,10],[2,5],[3,7],[4,8],[6,9],[11,12]]),perm([[3,4],[2,10],[5,9],[6,7]])];
const key=x=>String.fromCharCode(...x), C=(a,b)=>b.map(i=>a[i]), id=perm([]);
const E=[id], set=new Set([key(id)]);
for(let j=0;j<E.length;j++)for(const v of g){const a=C(v,E[j]);if(!set.has(key(a))){set.add(key(a));E.push(a)}}
const inv=E.filter(x=>x.every((y,j)=>y!==j&&x[y]===j));
function edges(p){return p.flatMap((q,i)=>q>i?[i*12+q]:[])}
const count=[new Map(),new Map(),new Map()];
for(const p of inv){const es=edges(p);for(let i=0;i<6;i++){
 const x=es[i];count[0].set(x,(count[0].get(x)||0)+1);
 for(let j=i+1;j<6;j++){
  const y=es[j],xy=144*x+y;count[1].set(xy,(count[1].get(xy)||0)+1);
  for(let k=j+1;k<6;k++){const z=144*xy+es[k];count[2].set(z,(count[2].get(z)||0)+1)}
 }
}}
const F=inv.filter(x=>x[0]===1&&x[2]===3), Q=E.filter(x=>[0,1,2,3].every(i=>x[i]===i));
const actions=Q.map(x=>F.map(y=>F.findIndex(z=>key(C(z,x))===key(C(x,y)))));
const ph=F.map(edges).map(z=>z.slice(2).map(t=>[1+(t/12|0),1+t%12]));
console.log({group:E.length,involutions:inv.length,counts:count.map(m=>[m.size,[...new Set(m.values())]]),F:ph,Q:Q.length,actions});

function expect(z,m){if(!z)throw Error(m)}
expect(E.length===95040&&inv.length===396,"group or fixed-point-free class");
expect(count[0].size===66&&[...count[0].values()].every(k=>k===36),"one mark");
expect(count[1].size===1485&&[...count[1].values()].every(k=>k===4),"two marks");
expect(count[2].size===7920&&[...count[2].values()].every(k=>k===1),"three marks");
expect([0,1,2,3].every(j=>new Set(actions.map(x=>x[j])).size===2),"factor orbits");
const z=g[1],cent=E.filter(x=>key(C(x,z))===key(C(z,x))), all=(1<<12)-1, b=1085;
function act(x,b){return x.reduce((a,v,i)=>a+((b>>i&1)<<v),0)}
expect(cent.length===240&&cent.every(x=>[b,all^b].includes(act(x,b))),"complement pair stabilizer");
expect(act(z,b)===(all^b)&&new Set(E.map(x=>act(x,b))).size===792,"nonhexad orbit");
console.log({complementPairOrbit:396});

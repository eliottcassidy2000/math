// Exhaustive ten-anchor replay, with all values integral.
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
const edge=(i,j)=>E.findIndex(([u,v])=>u===Math.min(i,j)&&v===Math.max(i,j));
const out=[];let graphs=0,passing=0,matrices=0,disconnected=0;
for(let mask=0;mask<32768;mask++)if(pop(mask)===10){
 graphs++;
 const J=Array.from({length:6},()=>[]);
 for(let b=0;b<15;b++)if(mask>>b&1){const [i,j]=E[b];J[i].push(j);J[j].push(i);}
 const visited=new Set([0]);for(const i of visited)for(const j of J[i])visited.add(j);if(visited.size!==6){disconnected++;continue;}const orders=[];
 for(let c=0;c<6;c++){
  const o=[c];while(o.length<6){
   const j=[0,1,2,3,4,5].filter(x=>!o.includes(x)).sort((x,y)=>
    J[y].filter(l=>o.includes(l)).length-J[x].filter(l=>o.includes(l)).length)[0];
   o.push(j);
  }
  orders.push(o.map((j,i)=>[j,J[j].filter(l=>o.indexOf(l)<i)]));
 }
 let count=0;
 for(let d=-18;d<=18;d++){
  const cols=[];
  for(let c=0;c<6;c++){
   const v=Array(6).fill(0),opts=[];v[c]=d;
   function go(i,sum){
    if(i===6){if(sum===2)opts.push(v.slice());return;}
    const [j,X]=orders[c][i],b=X[0];
    for(let t=0;t<=(b===c?0:2);t++){
     const z=2*t-v[b];
     if(X.some(l=>z+v[l]<0||z+v[l]>2*(l===c?0:2)))continue;
     v[j]=z;go(i+1,sum+z);
    }
   }
   go(1,d);if(!opts.length)break;cols.push(opts);
  }
  if(cols.length<6)continue;
  const seq=[0,1,2,3,4,5].sort((i,j)=>cols[i].length-cols[j].length),V=[];
  function sym(i){
   if(i===6){
    out.push({mask,V:V.map(v=>v.slice()),d});count++;return;
   }
   const j=seq[i];for(const v of cols[j])if(seq.slice(0,i).every(k=>v[k]===V[k][j])){V[j]=v;sym(i+1);}
  }
  sym(0);
 }
 
 if(count)passing++;matrices+=count;
}
if(graphs!==3003||disconnected!==6||passing!==1035||matrices!==2070)throw Error('census totals');
function perms(a){if(!a.length)return [[]];return a.flatMap((x,j)=>perms(a.filter((_,i)=>i!==j)).map(y=>[x,...y]));}
const pi=perms([0,1,2,3,4,5]).map(p=>E.map(([i,j])=>edge(p[i],p[j])));
const kind=new Map, counts=new Map;
for(const x of out){
 if(!kind.has(x.mask))kind.set(x.mask,Math.min(...pi.map(p=>p.reduce((v,j,i)=>v|((x.mask>>j&1)<<i),0))));
 const m=kind.get(x.mask);
 counts.set(m,(counts.get(m)??0)+1);
 if(m===6007){if(x.d!==0)throw Error("signed diagonal");continue;}
 if(![-1,0].includes(x.d))throw Error("unexpected diagonal");
 for(let i=0;i<6;i++){
  const p=x.V[i].findIndex((v,j)=>i!==j&&v===(x.d<0?-1:2));
  if(p<0||(x.mask>>edge(i,p)&1))throw Error("matching edge");
  for(let j=0;j<6;j++){
   const a=x.d<0?(i===j||p===j?-1:1):(p===j?2:0);
   if(x.V[i][j]!==a)throw Error("matching form");
  }
 }
}
const stats=[[2046,180,360],[6007,90,90],[6011,360,720],[6654,45,180],[7101,360,720]];
if(counts.size!==5)throw Error("shape count");
for(const [m,g,c] of stats)
 if(counts.get(m)!==c||[...kind.values()].filter(j=>j===m).length!==g)throw Error("shape totals");
const signed=out.filter(x=>x.mask===6007);
if(signed.length!==1)throw Error("signed multiplicity");
for(let i=0;i<6;i++)for(let j=0;j<6;j++){
 const a=Math.min(i,j),b=Math.max(i,j),id=10*a+b;
 if(signed[0].V[i][j]!==([4,14,25,35].includes(id)?2:id===45?-2:0))throw Error("signed form");
}
function screen(x,Hm){
 const J=E.filter((_,i)=>x.mask>>i&1).map(([a,b])=>(1<<a)|(1<<b));
 const powers=J.map((_,i)=>8**i),nn=1<<J.length;
 const code=Array.from({length:nn},(_,s)=>J.reduce((a,_,i)=>a+(s>>i&1)*powers[i],0));
 const H=Array(6).fill(0);
 E.forEach(([a,b],i)=>{if(Hm>>i&1){H[a]|=1<<b;H[b]|=1<<a;}});
 const T=x.V,gens=[];
 function product(P){return T.map((_,i)=>T.reduce((s,row,j)=>s+((P>>j&1)?row[i]:0),0));}
 for(let P=1;P<64;P++){
  const k=pop(P),Q=product(P),allowed=J.reduce((a,e,j)=>a|((e&P)?0:1<<j),0);
  const h=H.reduce((s,B,j)=>s+((P>>j&1)?pop(B):0),0),R=[];
  function gen(i,rem,l){
   if(i<5){for(let a=0;a<=rem;a++){R[i]=a;gen(i+1,rem-a,l)}return;}
   R[i]=rem;
   const D=Q.map((v,j)=>v-2*R[j]),a=J.map(e=>D.reduce((s,d,j)=>s+((e>>j&1)?d:0),0)/2);
   if(a.some(q=>q<0||q>l||!Number.isInteger(q)))return;
   const c=a.reduce((s,d,i)=>s+d*powers[i],0),pos=a.reduce((s,d,i)=>s|(d?1<<i:0),0);
   const cap=R.map((v,i)=>3*v-pop(H[i]&P)+2-2*(P>>i&1));if(cap.some(v=>v<0))return;
   for(let S=allowed;;S=(S-1)&allowed){
    if(cap.every((v,i)=>J.reduce((s,e,j)=>s+((S>>j&1)&&(e>>i&1)?1:0),0)<=v))
     gens.push({S,l,pos,c});
    if(!S)break;
   }
  }
  for(let l=1;l<=Math.min(k,Math.floor((2*k+2-h)/3));l++)gen(0,k-l,l);
 }
 function test(X){
  const by=new Map;
  for(const x of X){if(!by.has(x.S))by.set(x.S,new Set);by.get(x.S).add(x.pos);}
  return X.map(x=>{
   const options=[];
   for(let m=x.pos;;m=(m-1)&x.pos){
    if(by.has(m)&&[...by.get(m)].some(z=>(z&x.S)===x.S))options.push(m);
    if(!m)break;
   }
   const memo=new Map;
   function fill(l,c){
    if(!l)return !c;if(!c)return options.includes(0);
    const key=8*c+l;if(memo.has(key))return memo.get(key);
    let m=0;for(let i=0;i<J.length;i++)if(Math.floor(c/powers[i])%8)m|=1<<i;
    const b=m&-m;
    for(const s of options)if((s&b)&&(s&m)===s&&fill(l-1,c-code[s])){memo.set(key,true);return true;}
    memo.set(key,false);return false;
   }
   return {fits:fill(x.l,x.c),mate:new Set(options.filter(s=>fill(x.l-1,x.c-code[s])))};
  });
 }
 let X=gens,F;
 for(;;){F=test(X);let next=X.filter((_,i)=>F[i].fits);if(next.length===X.length)break;X=next;}
 let hit=0;
 for(let i=0;i<X.length;i++)for(let j=0;j<X.length;j++)
  if(F[i].mate.has(X[j].S)&&F[j].mate.has(X[i].S))hit|=X[i].S&X[j].S;
 return J.every((e,k)=>{
  if(hit>>k&1)return true;
  const q=product(e).map(v=>v/2);
  let cross=0;for(let i=0;i<6;i++)if(e>>i&1)for(let j=0;j<6;j++)if(H[i]>>j&1)cross+=q[j];
  return 2+3*q.reduce((s,v)=>s+v*v,0)-2*cross<=0;
 });
}
const survivors=[];
for(const [m] of stats)for(const x of out.filter(x=>x.mask===m&&x.d===0)){
 const C=32767^m,keep=[];
 for(let H=C;;H=(H-1)&C){if(screen(x,H))keep.push(H);if(!H)break;}
 if(keep.join()!==(m===6654?"1,0":""))throw Error([m,keep]);
 survivors.push([m,keep]);
}
if(survivors.length!==6)throw Error("representatives");
console.log({graphs,disconnected,passing,matrices,survivors});

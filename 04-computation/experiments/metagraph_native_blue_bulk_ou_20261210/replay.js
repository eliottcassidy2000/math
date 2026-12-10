const eq=(a,b)=>{if(a!==b)throw Error(a+" != "+b);};
function fact(x){let v=1;for(let i=2;i<=x;i++)v*=i;return v;}
function run(m){
 const tally=new Map();
 function step(order){
  const src=order.slice(0,-1),dst=order.slice(1);
  for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)for(let c=b+1;c<m;c++){
   const ids=[a,b,c];
   for(let bits=0;bits<8;bits++){
    const exp=Array(m).fill(0), factors=[], sites=[];
    let sign=1, ok=true;
    for(let u=0;u<3;u++){
     const j=ids[u], side=bits>>u&1;
     if(j===m-1){if(side){ok=false;break;}
      const t=order[m-1];exp[t]^=1;factors.push(m*m+t);sites.push([t]);
     }else{
      const x=src[j],y=dst[j];
      if(side){exp[y]^=1;factors.push(y*m+x);sign=-sign;}
      else {exp[x]^=1;factors.push(x*m+y);}
      sites.push([x,y]);
     }
    }
    if(!ok||exp[0]!==1||exp.slice(1).some(Boolean))continue;
    const key=factors.sort((x,y)=>x-y).join(",");
    const vertices=new Set(sites.flat()), group=ids.includes(m-1)?"terminal":vertices.size===5?"disjoint":"root-chain";
    const rec=tally.get(key)??[0,group];
    eq(rec[1],group);rec[0]+=sign;tally.set(key,rec);
   }
  }
 }
 function perm(ord,mask){
  if(ord.length===m){step(ord);return;}
  for(let i=1;i<m;i++)if(!(mask>>i&1))perm(ord.concat(i),mask|(1<<i));
 }
 perm([0],1);
 const groups={terminal:0,disjoint:0,"root-chain":0};
 for(const [v,g] of tally.values()){eq(v,-fact(m-4)*(g==="disjoint"?2:1));groups[g]++;}
 eq(groups.disjoint,(m-1)*(m-2)*(m-3)*(m-4)/2);
 eq(groups.terminal,(m-1)*(m-2)*(m-3));eq(groups["root-chain"],groups.terminal);
 console.log({m,rootedOrders:fact(m-1),...groups});
}
for(let m=4;m<=9;m++)run(m);
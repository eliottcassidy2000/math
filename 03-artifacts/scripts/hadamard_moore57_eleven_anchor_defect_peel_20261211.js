'use strict';

const edges=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if((i>>1)!==(j>>1)&&!(i===0&&j===2))edges.push((1<<i)|(1<<j));
const pop=a=>{let m=0;while(a){a&=a-1;m++}return m};
let states=[];
for(let P=0;P<64;P++)if(pop(P)>=2){
 const M=((P&21)<<1)|((P&42)>>1),D=Array(6);
 const allowed=edges.reduce((m,e,j)=>m|((e&P)?0:1<<j),0);
 function go(i,ell){
 if(i<6){for(let d=-1;d<=((M>>i)&1);d++){D[i]=d;go(i+1,ell+d);}return;}
 if(ell<1)return;
 const v=edges.map(e=>D.reduce((s,d,i)=>s+((e>>i&1)?d:0),0));
 if(v.some(x=>x<0))return;
 const mask=v.reduce((m,x,j)=>m+(x>0?(1<<j):0),0);
 for(let S=allowed;;S=(S-1)&allowed){if(D.every((d,i)=>edges.filter((e,j)=>(S>>j&1)&&(e>>i&1)).length<=3*(((M>>i)&1)-d)+2-2*((P>>i)&1)))states.push({P,S,ell,v,mask,D:D.slice()});if(S===0)break;}
 }
 go(0,0);
}
const list=[states.length];
let loop=0;
for(;;){
 let keep=[];
 const unique=[...new Map(states.map(x=>[x.S+':'+x.mask,[x.S,x.mask]])).values()];
 for(let x of states){
  const options=[...new Set(unique.filter(([S,M])=>(S&~x.mask)===0&&(x.S&~M)===0).map(y=>y[0]))];
  const vm=x.v.reduce((m,v,i)=>m+(v<<2*i),0), opts=options.map(S=>edges.reduce((m,_,i)=>m+(S>>i&1?1<<2*i:0),0));
  function can(q,v,i){
   if(q===0)return v===0;if(q===1)return opts.includes(v);
   const need=edges.reduce((m,_,j)=>m+((v>>2*j&3)?1<<j:0),0);
   for(let j=i;j<opts.length;j++)if(!(options[j]&~need)&&can(q-1,v-opts[j],j))return true;
   return false;
  }
  if(can(x.ell,vm,0))keep.push(x);
 }
 if(keep.length===states.length)break;states=keep;list.push(states.length);
}
console.log(list);
console.log(states.reduce((acc,x)=>{const k=[pop(x.P),x.ell,pop(x.S)].join('/');acc[k]=(acc[k]??0)+1;return acc},{}));
console.log(edges.map((e,j)=>states.filter(x=>x.S>>j&1).length)); console.log(edges.map((e,j)=>states.reduce((c,x)=>c+(x.S>>j&1?states.filter(y=>(y.S>>j&1)&&(y.S&~x.mask)===0&&(x.S&~y.mask)===0).length:0),0)));
const idx=edges.indexOf((1<<1)|(1<<3));
if(idx<0||list.join(",")!=="2339,963,292,204")throw Error("state counts");
for(const x of states)if(x.S>>idx&1)
 for(const y of states)if(y.S>>idx&1)
  if((x.S&~y.mask)===0&&(y.S&~x.mask)===0)throw Error("co-visible compatible pair");
console.log("No compatible defect-edge endpoints at the (1,3) anchor.");

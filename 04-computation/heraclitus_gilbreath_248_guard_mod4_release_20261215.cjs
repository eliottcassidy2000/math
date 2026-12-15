'use strict';

const anchor=191913031,L=191900000,U=191925000,A=new Uint8Array(U-L+1);
for(let d=2;d*d<=U;d++)for(let x=Math.ceil(L/d)*d;x<=U;x+=d)A[x-L]=1;
const p=[...A.keys()].filter(i=>!A[i]).map(i=>i+L),k=p.indexOf(anchor);
const lo=-235,hi=109,P=p.slice(k+lo,k+hi+1),tar=new Map([[11,56],[43,24],[96,6],[97,6],[98,4],[104,8],[106,6],[107,6],[16,6],[17,8]]);
const g=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
function check(F,guard=true,mod=true){
 let step=mod?4:2,A=P.slice(),B=P.slice();
 for(let i=1;i<P.length;i++)if(F[i])A[i]=A[i-1]+1+((P[i]-A[i-1]-1)%step+step)%step;
 for(let i=P.length-2;i>=0;i--)if(F[i])B[i]=B[i+1]-1-((B[i+1]-1-P[i])%step+step)%step;
 let checked=0;
 for(let d=1;d<=235;d++){
  const a=[],b=[];
  for(let i=0;i<A.length-1;i++){
   const x=A[i+1]-B[i],y=B[i+1]-A[i];
   a.push(d===1?Math.max(x,((x%step+step)%step)||step):x>=0?x:y<=0?-y:(mod?x&2:0));
   b.push(d===1?y:Math.max(-x,y));
  }
  [A,B]=[a,b];
  if(d===172)for(const [j,z] of tar){
    let i=j-lo-d;if(B[i]>z||([16,17,98].includes(j)&&A[i]!==z))return false;
  }
  if(d>=173&&guard){
   const q=d-172;
   for(let j=0;j<=hi;j++)if(q>=g(j)&&q<=Math.max(g(j),g(j-1))){let i=j-lo-d;if(B[i]===undefined||B[i]>4)return false;checked++;}
  }
  if(d===172&&!guard)return true;
 }
 return checked;
}


const released=[-234,-233,-232,-231,-230,-229,-228,-227,-225,-224,-223,-222,-220,-219,-218,-216,-215,-214,-213,-212,-210,-209,-208,-206,-205,-204,-203,-201,-200,-198,-197,-196,-193,-192,-191,-190,-189,-188,-185,-184,-181,-180,-179,-178,-176,-174,-173,-172,-170,-159,-158,-157,-150,-149,-147,-135,-65,-50,80,81,82,84,85,87,89,90,92,93,94,95,96,97,98,99,101,102,104,105,106,107];
const F=P.map((_,i)=>released.includes(i+lo));
if(P.length!==345||p[k-1]!==191912783||released.length!==80||check(F)!==143)throw Error('guard certificate');
let states=[[P[0],1n]];
for(let i=1;i<P.length;i++){
 const v=[];
 if(F[i]){
  let j=i;while(F[j])j++;
  for(let x=states[0][0]+1;x<P[j];x++)if((x-P[i])%4===0)v.push(x);
 }else v.push(P[i]);
 states=v.map(x=>[x,states.reduce((t,[y,z])=>y<x?t+z:t,0n)]).filter(t=>t[1]>0n);
}
if(states.length!==1)throw Error('fixed endpoint');
console.log({released:released.length,sourceCount:P.length,guardCells:143,lifts:String(states[0][1])});

"use strict";
const pop = x => { let p=0; while(x){x &= x-1; ++p;} return p; };
function distance(n,D,A) {
  const L=D.length, anc=r=>pop(A & r); let z=L+((A+1)===(1<<n)?1:0);
  for(let d=1;d<n;d++) if(n%(2*d)===0){
    const nd=D.filter(B=>B.every(j=>j%d===0&&(j/d)%2===1)).length;
    for(let r=0;r<d;r++){
      let c=0;for(let i=r;i<n;i+=d)c|=1<<i;
      z=Math.min(z,L-nd+anc(c));
    }
  }
  return z;
}
let distances=0, optima=0, layouts=0;
for(let n=2;n<=9;n++){
 const max=Math.floor(n/2), masklim=1<<n, vals=[];
 for(let j=1;j<3**n;j++){
   let q=j;const x=Array.from({length:n},()=>{let a=q%3;q=Math.floor(q/3);return a-1;});
   if(x.every(y=>!y))continue;
   let sm=0, lm=0;
   for(let i=0;i<n;i++)if(x[i])sm|=1<<i;
   for(let d=1;d<=max;d++)if(x.some((v,i)=>v+x[(i+d)%n]))lm|=1<<(d-1);
   vals.push([sm,lm]);
 }
 // Include the omitted constant negative word; the constant positive word is already present.
 const candidates=new Map();
 for(let mask=1;mask<1<<max;mask++){
   const o=Array.from({length:max},(_,i)=>i+1).filter(j=>mask&(1<<(j-1)));
   for(let cuts=0;cuts<1<<(o.length-1);cuts++){
     const D=[[o[0]]];
     for(let i=1;i<o.length;i++) if(cuts&(1<<(i-1)))D.push([o[i]]);else D.at(-1).push(o[i]);
     const lm=D.map(B=>B.reduce((s,j)=>s|(1<<(j-1)),0));
     const best=Array(D.length+2).fill(Infinity);
     const w=Array(masklim).fill(D.length+1);
     for(const [sup,l] of vals){const t=lm.filter(dom=>dom&l).length;if(t<w[sup])w[sup]=t;}
     for(let A=0;A<masklim;A++){
       let b=D.length+1;
       for(let sup=1;sup<masklim;sup++)b=Math.min(b,w[sup]+pop(A&sup));
       if(b!==distance(n,D,A))throw Error(JSON.stringify([n,D,A,b,distance(n,D,A)]));
       for(let d=0;d<=b;d++)best[d]=Math.min(best[d],pop(A));
       distances++;
     }
     for(let t=0;t<=D.length+1;t++){
       let bound=t>D.length?n:0;
       for(let d=1;d<n;d++)if(n%(2*d)===0)
         bound=Math.max(bound,d*Math.max(0,D.filter(B=>B.every(j=>j%d===0&&(j/d)%2===1)).length-(D.length-t)));
       if(best[t]!==bound||distance(n,D,(1<<bound)-1)<t)throw Error(JSON.stringify([n,D,t,best[t],bound]));
       optima++;
     }
     layouts++;
   }
 }
}
console.log({layouts,distances,optima,g12:Array.from({length:13},(_,a)=>distance(12,[[1],[2],[3],[4],[5],[6]],(1<<a)-1))});

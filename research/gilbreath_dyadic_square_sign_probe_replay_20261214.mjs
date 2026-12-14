// Exact all-sign check of dyadic square interaction degree.
let count=0,witness=0;
for(let r=1;r<=5;r++){
 const m=r*(r+1)/2,N=1<<m;
 for(let seed=0;seed<24;seed++){
  const d=seed===0?Array.from({length:r},(_,i)=>+(i===0||i===r-1)):Array.from({length:r},(_,i)=>((seed*31+i*53+i*i*seed)%17)-8);
  const vals=new Int32Array(N);
  for(let mask=0;mask<N;mask++){
   let x=[0];for(const q of d)x.push(x.at(-1)+q);let j=0;
   while(x.length>1){let z=[];for(let i=0;i<x.length-1;i++)z.push(((mask>>j++)&1?-1:1)*(x[i+1]-x[i]));x=z;}
   vals[mask]=x[0]*x[0];
  }
  for(let j=0;j<m;j++)for(let s=0;s<N;s++)if(s>>j&1) vals[s]-=vals[s^(1<<j)];
  for(let s=1;s<N;s++){let z=s,k=0;while(z){z&=z-1;k++;}
   if(vals[s]%(2**(k+1)))throw Error([r,seed,k,vals[s]]);
   if(seed===0 && k===2*(r-1) && vals[s]%(2**(k+2)))witness++;
   count++;
  }
 }
}
if(witness!==4)throw Error(witness);
console.log({count,witness});
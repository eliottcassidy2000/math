const base=[6,1,15,21,1,12,12,12,19,18,12,6,6,12];
const pivot=x=>x.toString(2).length-1;
const elim=(basis,x,insert)=>{while(x){const j=pivot(x);if(!basis[j]){if(insert)basis[j]=x;return false;}x^=basis[j];}return true;};
let S=base;
for(let B=8;B<=256;B*=2){
 const h=3*B-1,T=S.length;
 const M=x=>((x<<1n)^x^(x>>1n))&((1n<<BigInt(h))-1n);
 let rows=Array.from({length:h},(_,i)=>1n<<BigInt(i));
 const obs=[];
 for(let j=0;j<T;j++){
   elim(obs,rows[S[j]-1],true);
   if(j+1<T)rows=rows.map(M);
 }
 if(!rows.every(row=>elim(obs,row,false)))throw Error([h,T]);
 if(T!==15*B/8-1)throw Error('bound');
 console.log(h,T,obs.filter(Boolean).length);
 S=S.flatMap(i=>[2*i,2*i]).concat(1);
}

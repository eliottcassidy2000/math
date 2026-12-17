// node research/gauss-gilbreath-odd-disjoint-generator-replay.js
let families=0,pairs=0;
for(let m=1;m<=4;m++){
 const K=1<<m;
 for(let M=1;M<(1<<K);M+=2){
  const g=Array.from({length:K},(_,i)=>(M>>i)&1),c=g.slice();
  for(let b=1;b<K;b*=2)for(let i=0;i<K;i++)if(i&b)c[i]^=c[i^b];
  for(let i=0;i<K;i++)c[i]^=g[i];
  for(let T=0;T<K;T++){let p=0;for(let A=T;;A=(A-1)&T){p^=(c[A]&g[T^A]);pairs++;if(!A)break;}
   if(p!==+(T!==0))throw Error("odd split");
  }families++;
 }
}
if(families!==32906||pairs!==2657742)throw Error(JSON.stringify({families,pairs}));
console.log({families,pairs});
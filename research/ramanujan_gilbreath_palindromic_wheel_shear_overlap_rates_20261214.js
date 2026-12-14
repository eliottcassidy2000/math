const r=(()=>{
const mod=(a,p)=>(a%p+p)%p;
const count=(p,E,t=p,half=0)=>{let z=1n;for(let j=1;j<=t;j++){
 const u=new Set(E.flatMap(([c,a])=>(a?[a,-a]:[0]).map(x=>mod(x-c*(j-half),p))));z*=BigInt(p-u.size);
}return z;};
let pair=0,triple=0,pal=0;const sample={};
for(const p of [5,7,11,13,17,19]){
 const P=BigInt(p),k=(p-1)/2,B=(P-3n)**4n*(P-4n)**(P-4n),A=(P-2n)*(P-3n)**2n*(P-4n)**(P-3n);
 for(let c=1;c<p;c++)for(let a=1;a<=k;a++)for(let b=1;b<=k;b++){
  if(count(p,[[0,a],[c,b]])!==(a===b?A:B))throw Error('pair');pair++;
  if(p<=11 && a!==b)for(let e=0;e<p;e++)for(let d=1;d<=k;d++){
   if((e===0&&d===a)||(e===c&&d===b))continue;
   if(count(p,[[0,a],[c,b],[e,d]])>A)throw Error('triple');triple++;
  }
 }
}
for(const p of [3,5,7])for(const odd of [0,1])for(let t=1;t<=(p===5?6:4);t++){
 let hist=Array(p+1).fill(0),h=Math.floor(p/2)+1;
 for(let i=0;i<p**t;i++){
  let v=i,g=Array.from({length:t},()=>{let a=v%p;v=Math.floor(v/p);return a;});
  const raw=g.concat(g.slice(0,t-odd).reverse()),S=[0];for(const x of raw)S.push(mod(S.at(-1)+x,p));
  const n=raw.length,ctr=mod(h*(S[0]+S[n]),p),pos=S.slice(Math.floor(n/2)+1);
  let k=0;
  for(let c=0;c<p;c++){
   const direct=new Set(S.map((x,i)=>mod(x+i*c,p))).size<p;
   const P=new Set(odd?[]:[0]);
   pos.forEach((s,j)=>{let d=j+1-(odd?h:0);const x=mod(s-ctr+c*d,p);P.add(x);P.add(mod(-x,p));});
   if(direct!==(P.size<p))throw Error('center');if(direct)k++;
  }
  hist[k]++;pal++;
 }
 if(p===5&&t===5)sample[odd?'odd':'even']=hist;
}
return {pair,triple,pal,sample};
})();
if(r.pair!==3234||r.triple!==11348||r.pal!==44900)throw Error("incomplete replay");
console.log(r);

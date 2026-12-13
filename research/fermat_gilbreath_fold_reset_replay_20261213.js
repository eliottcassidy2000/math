const gcd=(x,y)=>y?gcd(y,x%y):x;
const pop=x=>x?1+pop(x&(x-1)):0;
const image=(s,v,M)=>{let t=0;for(let i=0;i<M;i++)if(s>>i&1)t|=1<<(i>=v?i-v:v-i-1);return t;};
let checked=0;
for(let M=1;M<=9;M++)for(let m=1;m<(1<<M);m++){
 const V=Array.from({length:M},(_,j)=>j+1).filter(x=>m>>(x-1)&1), d=V.reduce(gcd);
 const q=[(1<<M)-1], seen=new Set(q);
 for(let i=0;i<q.length;i++)for(const v of V){const w=image(q[i],v,M);if(!seen.has(w)){seen.add(w);q.push(w);}}
 if(!seen.has((1<<d)-1)||Math.min(...q.map(pop))!==d)throw Error('rank');
 checked++;
}
for(let k=1;k<=4;k++){
 const M=1<<k, seed=Array.from({length:k},(_,j)=>M>>(j+1)), pulse=[];
 for(let a=seed;a.length;a=a.slice(1).map((v,j)=>Math.abs(v-a[j])))pulse.push(a[0]);
 const out=[];
 function search(s,w){if(w.length===k){if(s===1)out.push(w.join());return;}
  if(pop(s)<(1<<(k-w.length)))return;for(let v=0;v<=M;v++)search(image(s,v,M),[...w,v]);}
 search((1<<M)-1,[]);
 if(out.length!==1||out[0]!==seed.join()||pulse.join()!==seed.join())throw Error('optimal word');
}
console.log({checked,dyadicCaps:[2,4,8,16]});

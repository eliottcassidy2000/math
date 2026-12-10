const eq=(a,b)=>{if(a!==b)throw Error(a+" != "+b)};
let seed=132371;
function rng(n){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>7)%n;}
let boards=0, joins=0, checks=0, oc=0, xc=0;
for(const p of [2,3])for(const [n,r] of [[1,2],[2,2],[2,3],[3,2]]){
 const q=p**n, V=q**r, pow=Array.from({length:r},(_,i)=>q**i);
 const add=(x,y,k=1)=>pow.reduce((z,t)=>z+((Math.floor(x/t)%q+k*(Math.floor(y/t)%q))%q)*t,0);
 const extend=(S,x)=>{if(S.has(x))return S;const o=new Set(S);let f=x;while(!S.has(f)){for(const y of S)o.add(add(y,f));f=add(f,x);}return o;};
 const key=S=>Array.from(S).sort((a,b)=>a-b).join(',');
 for(let rep=0;rep<55;rep++){
  boards++;
  const c=rng(V), C=extend(new Set([0]),c), N=5;
  const row=Array.from({length:N},()=>{const d=1+rng(n);return add(0,rng(V),p**(n-d));});
  const wt=[7,13,19,31,37], modules=new Map(), actual=Array(V).fill(Infinity), predicted=actual.slice();
  for(let mask=0;mask<1<<N;mask++){
   let M=C,w=1,t=0;
   for(let i=0;i<N;i++)if(mask>>i&1){M=extend(M,row[i]);w*=wt[i];t++;}
   if(t<=r)for(const x of M)actual[x]=Math.min(actual[x],w);
   const k=key(M);if(!modules.has(k))modules.set(k,[M,w]);else modules.get(k)[1]=Math.min(modules.get(k)[1],w);
  }
  for(const [M,w] of modules.values()){
   const pM=new Set([...M].map(x=>add(0,x,p)));
   let B=extend(pM,c), greedy=1, support=0;
   for(let i=0;i<N;i++)if(M.has(row[i])&&!B.has(row[i])){
    B=extend(B,row[i]);greedy*=wt[i];support++;
   }
   eq(B.size,M.size);eq(greedy,w); if(support>r)throw Error("dimension");
   for(const x of M)predicted[x]=Math.min(predicted[x],greedy);
   joins++;
  }
  for(let i=0;i<V;i++){eq(actual[i],predicted[i]);checks++;}
 }
}
const triples=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)triples.push((1<<i)|(1<<j)|(1<<k));
for(let mask=0;mask<1<<20;mask++){
 if((mask&15)!==3)continue;
 let cover=false,span=false;
 for(let i=0;i<20;i++)if(mask>>i&1)for(let j=i+1;j<20;j++)if(mask>>j&1){
  cover||=(triples[i]&triples[j])===0; span||=(triples[i]^triples[j])===63;
 }
 eq(cover,span);xc++;if(cover)oc++;
}
console.log({boards,joins,checks,exactCoverBanks:xc,withCover:oc});
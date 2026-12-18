// Node.js, dependency-free. Simultaneous F2 orbit census and multiplier ranks.
const M=[];for(let x=0;x<=3;x++)for(let y=0;y<=3-x;y++)M.push([x,y,3-x-y]);
const idx=new Map(M.map((v,i)=>[v.join(),i])), groups=[];
for(let a=1;a<8;a++)for(let b=1;b<8;b++)for(let c=1;c<8;c++)if(new Set([0,a,b,c,a^b,a^c,b^c,a^b^c]).size===8)
  groups.push([a,b,c]);
const maps=groups.map(g=>M.map(m=>{
 let V=[[0,0,0]];
 for(let j=0;j<3;j++)for(let r=0;r<m[j];r++){
   const W=new Map();
   for(const v of V)for(let i=0;i<3;i++)if(g[j]>>i&1){const w=v.slice();w[i]++;const k=w.join();if(W.has(k))W.delete(k);else W.set(k,w);}
   V=[...W.values()];
 }
 return V.reduce((a,v)=>a^(1<<idx.get(v.join())),0);
}));
const seen=new Set(), reps=[];
for(let mask=0;mask<1024;mask++)if((mask&32)&&!seen.has(mask)){
 const orbit=new Set(maps.map(F=>F.reduce((a,b,i)=>mask>>i&1?a^b:a,0)));
 for(const x of orbit){if(!(x&32))throw Error("marked coefficient");seen.add(x);}
 reps.push([mask,orbit.size]);
}
if(seen.size!==512)throw Error("census");
const result=[];
for(const L of [4,8,16,32]){
 const levels=Array.from({length:3*L},()=>[]),address=(x,y,z)=>x+L*y+L*L*z;
 for(let x=0;x<L;x++)for(let y=0;y<L;y++)for(let z=0;z<L;z++)levels[x+y+z].push([x,y,z]);
 const P=levels.map(V=>new Map(V.map(([x,y,z],i)=>[address(x,y,z),i])));
 const out=[];
 for(const [mask,size] of reps){
  const terms=M.filter((_,i)=>mask>>i&1);let rank=0;
  for(let j=0;j+3<levels.length;j++){
   const basis=new Map();
   for(const [x,y,z] of levels[j]){
    let v=0n;
    for(const [a,b,c] of terms)if(x+a<L&&y+b<L&&z+c<L)v^=1n<<BigInt(P[j+3].get(address(x+a,y+b,z+c)));
    while(v){const h=v.toString(16),i=4*(h.length-1)+Math.floor(Math.log2(parseInt(h[0],16)));
     if(!basis.has(i)){basis.set(i,v);rank++;break;}v^=basis.get(i);}
   }
  }
  out.push([mask,size,rank]);
 }
 if(out.some(([mask,size,r])=>r<(L-1)**3)||out.filter(([mask,size,r])=>r===(L-1)**3).map(a=>a[0]).join()!=="32,112,635")throw Error("sharp cases");
 result.push([L,out]);
}
console.log(JSON.stringify(result));

function* match(g,s,a) {
 if(!a.length){yield [];return;}
 const [u,...b]=a;
 for(const v of b)if(Math.min(v-u,g-v+u)>s)
  for(const rest of match(g,s,b.filter(x=>x!==v)))yield [[u,v],...rest];
}
let count=0, banks=0;
for(let g=7;g<=9;g+=2)for(let h=5;h<g;h+=2){
 const s=(h-1)/2,B=[],a=Array.from({length:g-1},(_,i)=>i+1);
 for(let i=0;i<g;i++)for(let j=1;j<=s;j++)B.push([i,(i+j)%g]);
 const L=g<=9?[...match(g,s,a)]:[
  Array.from({length:(g-1)/2},(_,j)=>[(2*j+1)*((g-1)/2)%g,(2*j+2)*((g-1)/2)%g])
 ];
 for(const M of L){
  const E=B.concat(M),z=new Int8Array(g); banks++;
  for(let m=0;m<3**g;m++){
   let v=m,p=0;for(let i=0;i<g;i++){z[i]=v%3-1;v=Math.floor(v/3);p|=Math.abs(z[i]);}
   if(!p)continue;
   let w=Math.abs(z[0]),max=w;
   for(const [i,j] of E){let u=Math.abs(z[i]+z[j]);w+=u;max=Math.max(max,u);}
   if(w<(max===2?2*h:h))throw Error(JSON.stringify([g,h,M,m,w,max]));
   count++;
  }
 }
}
console.log({count,banks});
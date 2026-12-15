// Simple odd-incidence bank: powers of the cycle + a matching + one singleton.
function bank(g,h){
 const edges=[];
 for(let i=0;i<g;i++)for(let s=1;s<=(h-1)/2;s++)edges.push([i,(i+s)%g]);
 const a=(g-1)/2;
 for(let j=1;j<g;j+=2)edges.push([(j*a)%g,((j+1)*a)%g]);
 if(edges.length!==(g*h-1)/2||new Set(edges.map(([i,j])=>i<j?i+','+j:j+','+i)).size!==edges.length)
  throw Error('repeated pair');
 const incident=Array(g).fill(0);incident[0]=1;
 for(const [i,j] of edges){incident[i]++;incident[j]++;}
 if(incident.some(u=>u!==h))throw Error('wrong degree');
 return edges;
}
let tested=0;
for(let g=7;g<=11;g+=2)for(let h=5;h<g;h+=2){
 const edges=bank(g,h),x=new Int8Array(g);let min=Infinity;
 for(let v=0;v<3**g;v++){
  let m=v,nonzero=false;
  for(let i=0;i<g;i++){x[i]=m%3-1;m=Math.floor(m/3);nonzero||=x[i]!==0;}
  if(!nonzero)continue;
  let hits=Number(x[0]!==0);
  for(const [i,j] of edges)hits+=Number(x[i]+x[j]!==0);
  min=Math.min(min,hits);tested++;
 }
 if(min!==h)throw Error([g,h,min]);
}
for(let g=7;g<=101;g+=2)for(let h=5;h<g;h+=2)bank(g,h);
console.log({tested});

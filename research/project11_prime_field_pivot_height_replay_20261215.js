// node. Verify the box bound for all lines/hyperplanes in small dimensions.
const mod=(x,p)=>(x%p+p)%p;
function* cube(lo,hi,d,pre=[]){
 if(!d){yield pre;return;}
 for(let i=lo;i<=hi;i++)yield* cube(lo,hi,d-1,[...pre,i]);
}
function* projective(p,s){
 for(let k=0;k<s;k++)for(const x of cube(0,p-1,s-k-1))yield [...Array(k).fill(0),1,...x];
}
let tests=0;
for(const p of [2,3,5,7,11,13,17])for(const s of [2,3,4]){
 const lineB=Math.floor(Math.pow(p,(s-1)/s));
 const planeB=Math.floor(Math.pow(p,1/s));
 const xs=[...cube(-planeB,planeB,s)].filter(x=>x.some(Boolean));
 for(const v of projective(p,s)){
   let ok=false;
   for(let a=1;a<p;a++)if(v.every(x=>{const y=mod(a*x,p);return Math.min(y,p-y)<=lineB;})){ok=true;break;}
   if(!ok)throw Error("line");
   if(!xs.some(x=>mod(x.reduce((z,e,i)=>z+e*v[i],0),p)===0))throw Error("hyperplane");
   tests+=2;
 }
}
console.log({tests});

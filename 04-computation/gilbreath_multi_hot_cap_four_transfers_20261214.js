
function run(Q,H,K,D=100,sep=1,forbid=[]){
 const mods=Array.from({length:D+2},(_,i)=>i+3).filter(p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return Q===0||Q%p===0;});
 const legal=w=>{if(forbid.some(s=>w.includes(s)))return false;let prev=-Infinity;for(let i=0;i<w.length;i++)if(+w[i]===H){if(i-prev<sep)return false;prev=i;}for(let p of mods){if(p>w.length+1)break;let x=0,b=0;const seen=new Uint8Array(p);seen[0]=1;for(let i=0;i<w.length;i++){x=(x+2*(w.charCodeAt(i)-47))%p;if(!seen[x]){seen[x]=1;b++;}}if(b===p-1)return false;}return true;};
 const ap=w=>{const a=Array.from(w,Number);for(let j=a.length-1;j;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];};
 let live=new Map();
 function seed(w,r,k){
  if(r){for(let g=0;g<4;g++)seed(w+g,r-1,k);if(k<K)seed(w+H,r-1,k+1);}
  else if(k>0&&legal(w)&&ap(w)>=2)live.set(w,k);
 }
 seed("",5,0);
 function summary(){
 const counts=new Array(K+1).fill(0),bySep={};
 for(const [w,k] of live){counts[k]++;if(k===2){const s=w.lastIndexOf(String(H))-w.indexOf(String(H));bySep[s]=(bySep[s]??0)+1;}}
 return [counts,bySep];
 }
 const out=[[4,...summary()]],maxPerSep={};
 let last=[...live.keys()];
 for(let d=5;d<=D&&live.size;d++){
   let next=new Map();
   for(let [w,k] of live)for(let g=0;g<=(k<K?4:3);g++){
    const a=String(g===4?H:g);
    for(let x of [a+w,w+a]){
     
     if(!next.has(x)&&legal(x)&&ap(x)>=2)next.set(x,k+(g===4));
    }
   }
   live=next;
   if(live.size)last=[...live.keys()];
   const a=summary();out.push([d,...a]);for(const s in a[1])maxPerSep[s]=d;
   if(live.size>600000)break;
 }
 return {Q,H,K,out,maxPerSep,last:last.slice(0,25),lastN:last.length};
}
const jobs=[[105,1,18],[105,2,31],[105,3,40],[105,4,41],[105,5,51],[1155,2,24],[1155,3,30],[0,1,18],[0,2,24],[0,3,27]];
for(const [W,K,A] of jobs){const x=run(W,4,K);if(x.out.at(-1)[0]!==A||x.out.at(-1)[1].some(Boolean))throw Error([W,K,A]);}
for(const [gap,depth] of [[9,19],[8,26],[7,27],[6,27],[5,33],[4,33],[3,33]]){const a=run(105,4,80,70,gap);if(a.out.at(-1)[0]!==depth||a.out.at(-1)[1].some(Boolean))throw Error([gap,depth]);}
const a=run(105,4,80,70,1,["404"]);if(a.out.at(-1)[0]!==35||a.out.at(-1)[1].some(Boolean))throw Error("404");

function interiorActual(X,H=4,K=2){
 const bad=new Uint8Array((X>>1)+1),p=[];
 for(let x=3;x*x<=X;x+=2)if(!bad[x>>1])for(let j=x*x;j<=X;j+=2*x)bad[j>>1]=1;
 for(let x=3;x<=X;x+=2)if(!bad[x>>1])p.push(x);
 const norm=Uint16Array.from(p.slice(1),(v,i)=>(v-p[i])/2-1);
 const hs=new Uint32Array(norm.length+1),other=new Uint32Array(norm.length+1);
 for(let i=0;i<norm.length;i++){hs[i+1]=hs[i]+(norm[i]===H?1:0);other[i+1]=other[i]+(norm[i]>=4&&norm[i]!==H?1:0);}
 let row=norm.slice(),best=null;
 for(let d=0;d<=70;d++){
  for(let i=0;i<row.length;i++)if(row[i]>=2&&hs[i+d+1]-hs[i]===K&&other[i+d+1]===other[i]){best={d,H,K,ap:row[i],word:Array.from(norm.slice(i,i+d+1)),primes:p.slice(i,i+d+2)};break;}
  for(let i=0;i+1<row.length;i++)row[i]=Math.abs(row[i]-row[i+1]);row=row.subarray(0,row.length-1);
 }
 return best;
}
console.log([1,2,3].map(k=>interiorActual(20000000,4,k)));

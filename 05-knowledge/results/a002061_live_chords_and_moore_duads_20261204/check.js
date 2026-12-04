
const E=Array.from({length:7},(_,i)=>Array.from({length:5-i},(_,j)=>[i,i+j+2])).flat(), H=new Uint16Array(32768), d=new Uint16Array(128*7), out=new Uint8Array(7);
for(let m=0;m<32768;m++){
 out.fill(0);d.fill(0);
 for(let j=0;j<6;j++)out[j]=1<<(j+1);
 for(let k=0;k<E.length;k++){const [a,b]=E[k];if(m>>k&1)out[b]|=1<<a;else out[a]|=1<<b;}
 for(let j=0;j<7;j++)d[(1<<j)*7+j]=1;
 for(let s=1;s<127;s++)for(let v=s;v;v&=v-1){let i=31-Math.clz32(v&-v),x=d[7*s+i];if(x)for(let u=out[i]&~s;u;u&=u-1){let z=u&-u,j=31-Math.clz32(z);d[7*(s|z)+j]+=x;}}
 for(let i=0;i<7;i++)H[m]+=d[127*7+i];
}
const rails=[57,73,91,111,133,157], indicator=new Uint8Array(200);
rails.forEach((x,k)=>indicator[x]=1<<k);
const rank=x=>{let k=0;while(k<rails.length&&rails[k]<=x)k++;return k;};
let order=Array.from({length:32768},(_,m)=>m).sort((a,b)=>H[a]-H[b]);
function shortest(bg,bits,all){
 const vertices=all?order:Array.from({length:1<<bits.length},(_,k)=>bg^bits.reduce((a,b,i)=>a^((k>>i&1)?b:0),0)).sort((a,b)=>H[a]-H[b]);
 let best=255;const L=new Uint8Array(32768), U=new Int32Array(32768);L.fill(255);U.fill(-1);
 let end;
 for(let v of vertices){
   let h=H[v];if(h<57||h>157)continue;
   if(h===57)L[v]=0;
   if(L[v]===255)continue;
   if(h===157){if(L[v]<best){best=L[v];end=v;}continue;}
   let next=rails[rank(h)];
   for(let b of bits){let w=v^b;if(H[w]>h&&H[w]<=next&&L[w]>L[v]+1){L[w]=L[v]+1;U[w]=v;}}
 }
 let witness=[];if(end!==undefined)for(let q=end;q>=0;q=U[q])witness.unshift(q);
 return [best,witness];
}
const result={};
for(let w=4;w<=7;w++){
 let found=0,routes=0,best=255,witness=[],one=null;
 function leaf(bits,mask){
   const B=32767^mask, seen=new Uint8Array(32768);
   for(let q=0;q<32768;q++)seen[q&B]|=indicator[H[q]];
   for(let s=B;;s=(s-1)&B){
    if(seen[s]===63){
      found++;if(!one)one=[s,mask];
      const [v,r]=shortest(s,bits,false);if(v<255){routes++;if(v<best){best=v;witness=r;}}
    }
    if(!s)break;
   }
 }
 function rec(bits,start,mask){if(bits.length===w){leaf(bits,mask);return;}for(let i=start;i<=15-w+bits.length;i++)rec([...bits,1<<i],i+1,mask|(1<<i));}
 rec([],0,0);
 result[w]={found,routes,best,witness,one};
}
const free=shortest(0,E.map((_,i)=>1<<i),true);
const readOnce=[1911,1910,3958,12150,11126,11134,11118,11086,27470,26958,27086];
const moves=readOnce.slice(1).map((m,i)=>m^readOnce[i]);
const tight={result,free,readOnce:readOnce.map(x=>H[x]),moves:moves.map(x=>E[31-Math.clz32(x)]),distinct:new Set(moves).size};

if(result[4].found!==0||result[5].found!==1550||result[6].routes!==0||result[7].routes!==234||result[7].best!==11||free[0]!==10||tight.distinct!==10||String(tight.readOnce)!=="57,65,69,71,73,81,91,111,133,155,157")throw Error("census mismatch");
console.log(JSON.stringify(tight,null,2));


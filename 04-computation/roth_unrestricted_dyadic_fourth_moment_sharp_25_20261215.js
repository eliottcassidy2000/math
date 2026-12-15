
const M=(x,m)=>((x%m)+m)%m;
const moments=a=>a.reduce(([s,w,u,v],r)=>[s+r,w+r*r,u+r**3n,v+r**4n],[0n,0n,0n,0n]);
const qpow=(b,k)=>2n**BigInt(b+k);
function fix(n,target,full,steps){
 const [Z,W,U,P]=target.map(BigInt);const low=full?5:3;
 if(M(Z-U,2n)||M(Z-W,2n)||M(P-W+2n*(Z-U),8n))return null;
 let N=Number(M(P-BigInt(low),16n))+low;
 if(N>n-low)throw Error("not enough places");
 let a=Number(M((P-2n*W+BigInt(N))/8n,4n));
 let b=Number(M((BigInt(N)-(2n*U-W))/4n-BigInt(a),4n));
 if(a===0&&n-N>=5)a=4;if(b===0&&N>=5)b=4;
 const cs=[n-N-a,N-b,a,b];
 let x=cs.flatMap((c,j)=>Array(c).fill(BigInt(j)));
 if(full&&cs.some(q=>q===0))throw Error("not smooth in four slots");
 const fixed=[...new Set(x)].map(y=>x.indexOf(y)).slice(0,full?4:3);
 const bits=(raw,k)=>{
   const [z,w,u,p]=moments(raw);
   return !M(z-Z,qpow(3,k))&&!M(w-W,qpow(4,k))&&!M(2n*(u-U)-(w-W),qpow(5,k))&&!M((p-P)-2n*(w-W),qpow(full?6:5,full?k:0));
 };
 function move(h,k){
   for(let j=0;j<(1<<fixed.length);j++){
    const y=[...x];fixed.forEach((i,l)=>{if(j&(1<<l))y[i]+=h;});
    if(bits(y,k)){x=y;return;}
   }
   throw Error(JSON.stringify({n,target:target.map(String),full,steps,a,b,N,k,h:String(h)}));
 }
 move(4n,0);for(let k=1;k<=steps;k++)move(qpow(k+2,0),k);
 let y=moments(x);
 if(y.slice(0,3).some((a,i)=>M(a-[Z,W,U][i],2n**BigInt(steps)))||M(y[3]-P,2n**BigInt(full?steps:5)))throw Error("target does not match");
 return x;
}
let n32=0,n64=0,deep=0;
for(let z=0;z<8;z++)for(let w=0;w<8;w++)for(let u=0;u<8;u++){
 if(((z-w)&1)||((z-u)&1))continue;
 const base=Number(M(BigInt(w-2*(z-u)),8n));
 for(let j=0;j<8;j++){if(fix(25,[z,w,u,base+8*j],true,2))n64++;if(j<4&&fix(21,[z,w,u,base+8*j],false,2))n32++;}
}
let seed=91237;const rng=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt(seed)*27117838401732039n;};
for(let j=0;j<300;j++){const v=[2n*rng(),2n*rng(),2n*rng(),0n];v[3]=M(v[1]-2n*(v[0]-v[2]),8n)+8n*rng();if(fix(25,v,true,74))deep++;}
console.log(JSON.stringify({n32,n64,deep,twenty:fix(21,[2,6,4,18],false,0).map(Number),twentyfour:fix(25,[4,4,0,52],true,1).map(Number)}));

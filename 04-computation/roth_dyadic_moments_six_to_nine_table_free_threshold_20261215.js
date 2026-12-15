
const mod=(a,m)=>((a%m)+m)%m;
const arr=(n,x)=>Array(n).fill(x);
const mom=x=>x.reduce(([s,w,u],r)=>[s+r,w+r*r,u+r*r*r],[0n,0n,0n]);
function mixed(n,Z,W,U,depth){
 [Z,W,U]=[Z,W,U].map(BigInt);
 if(mod(Z-W,2n)||mod(Z-U,2n))return null;
 let odd=Number(mod(W-2n*(Z-U),8n));if(!odd)odd=8;
 if(odd>=n)return null;
 const ev=n-odd;
 let x=null,selected=[];
 for(let a=0;a<=ev;a++)for(let b=0;b<=odd;b++){
  if(mod(W-BigInt(odd)-4n*BigInt(a),8n)||mod(U-BigInt(odd)-2n*BigInt(b),4n)
   ||mod(2n*U-W-BigInt(odd)-12n*BigInt(a+b),16n))continue;
  let q=[...arr(ev-a,0n),...arr(odd-b,1n),...arr(a,2n),...arr(b,3n)];
  const first=[...new Set(q)].map(y=>q.indexOf(y));
  if(first.length>=3&&!x){x=q;selected=first.slice(0,3);}
 }
 if(!x)throw Error("no mod4 seed");
 function targetTest(q,l){
   const [s,w,u]=mom(q);
   return !(mod(s-Z,2n**BigInt(l+3))||mod(w-W,2n**BigInt(l+4))||mod(2n*(u-U)-(w-W),2n**BigInt(l+5)));
 }
 function amend(x,step,check){
  for(let b=0;b<8;b++){
   const y=[...x];selected.forEach((i,j)=>{if(b&(1<<j))y[i]+=step;});
   if(check(y))return y;
  }
  throw Error("singular selected triple");
 }
 x=amend(x,4n,q=>targetTest(q,0));
 for(let l=1;l<=depth;l++)x=amend(x,2n**BigInt(l+2),q=>targetTest(q,l));
 if(mom(x).some((a,j)=>mod(a-[Z,W,U][j],1n<<BigInt(depth))))throw Error("invalid tape");
 return x;
}
let small=[],hi=0;
for(const n of [6,7,8,9,10]){let count=0;
 for(let z=0;z<32;z++)for(let w=0;w<32;w++)for(let u=0;u<32;u++)if(mixed(n,z,w,u,0))count++;
 if(count!==1024*Math.min(n-1,8))throw Error("bad count");
 small.push(count);
}
let seed=104729;const hash=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt(seed)*12345678910987654321n;};
for(let k=0;k<300;k++){const n=8+k%5;const t=hash()%2n;
 const q=[hash(),hash(),hash()].map(u=>2n*u+t);if(mixed(n,...q,68))hi++;
}
console.log(JSON.stringify({small,hi}));
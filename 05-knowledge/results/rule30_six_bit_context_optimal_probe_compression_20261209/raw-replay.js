"use strict";
const ok=(x,s)=>{if(!x)throw Error(s)},pc=n=>{let t=0;for(;n;n&=n-1n)t++;return t;};
function F(x){let a=[0,...Array.from({length:6},(_,j)=>x>>j&1)];while(a.length>1)a=a.slice(1,-1).map((b,i)=>a[i]^(b|a[i+2]));return a[0];}
const T=Array.from({length:64},(_,x)=>F(x));
ok(T.reduce((a,b)=>a+b,0)===40,"24:40 first split");
const active=[];
for(let lo=0;lo<16;lo++){
 const g=T[lo], h=T[lo+16]^g;if(h)active.push(lo);
 for(let hi=0;hi<4;hi++)ok(T[lo+16*hi]===(g^(h&+(hi>0))),"OR seam");
}
ok(active.join()==="0,2,12,15","four active bases");
const panel=[0,17,20,21,32,33,36,37,50,51,58,59];
ok(new Set(T.map((_,x)=>panel.map(s=>T[x^s]).join(""))).size===64,"12 raw samples");
const P=Array.from({length:64},(_,s)=>{let k=0n;for(let x=0;x<64;x++)if(T[x^s])k|=1n<<BigInt(x);return k});
const ALL=(1n<<64n)-1n,M=new Map();
function solve(S,n,depth){
 if(n<=1)return -1;if(n>2**depth)return -2;
 const k=(S<<4n)+BigInt(depth);if(M.has(k))return M.get(k);
 let opts=[];
 for(let j=0;j<64;j++){let b=S&P[j],t=pc(b);if(t>0&&t<n&&t<=2**(depth-1)&&n-t<=2**(depth-1))opts.push([j,b,t]);}
 opts.sort((u,v)=>Math.abs(n-2*u[2])-Math.abs(n-2*v[2]));
 for(let [j,b,t] of opts){const c=n-t;let l=(c>=t)?solve(S^b,c,depth-1):solve(b,t,depth-1);
  if(l!==-2&&(c>=t?solve(b,t,depth-1):solve(S^b,c,depth-1))!==-2){M.set(k,j);return j;}}
 M.set(k,-2);return -2;
}
const first=P[0];
ok(solve(ALL^first,24,6)>=0&&solve(first,40,6)>=0,"seven raw queries");
for(let x=0;x<64;x++){
 let S=T[x]?first:ALL^first,n=pc(S),d=6;
 while(n>1){const j=solve(S,n,d--);ok(j>=0,"adaptive tree");S=T[x^j]?S&P[j]:S&~P[j];n=pc(S);}
 ok(S===(1n<<BigInt(x))&&d>=0,"adaptive leaf");
}
console.log({fixed:panel,adaptiveWorstCase:7,activeBases:active});

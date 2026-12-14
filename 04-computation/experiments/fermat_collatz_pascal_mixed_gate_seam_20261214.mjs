
const MOD=1n<<150n, inverse3=(2n*MOD+1n)/3n;
function decode(a) {
 let q=1n,x=0n;
 for(let i=0n;a;i++,a>>=1n) if(a&1n){
   q=q*inverse3%MOD; x=(x-(1n<<i)*q)%MOD;
 }
 return (x+MOD)%MOD;
}
const cache=new Map();
function mask(t) {
 if(!cache.has(t)){
   let m=0n; for(let j=0;j<=t;j++)if((j&t)===j)m|=1n<<BigInt(j);
   cache.set(t,m);
 }
 return cache.get(t);
}
function mixed(t,starts,base) {
 let a=0n;
 for(let j=0;j<1<<starts.length;j++){
   let z=base,p=starts.length;
   for(let i=0;i<starts.length;i++) if(j>>i&1){z^=mask(t)<<BigInt(starts[i]);p--;}
   a+=(p%2?-1n:1n)*decode(z);
 }
 return a;
}
let checks=0;
for(const t of [1,2,3,6,26,27,31,63,127])
 for(let b=1;b<=20;b++)for(let j=0;j<b;j++)for(let k=j;k<b;k++)
 for(const base of [0n,0x39aef02n]){
   const starts=j===k?[j,b]:[j,k,b], n=b+starts.length-1;
   const x=mixed(t,starts,base), gate=1n<<BigInt(n);
   const on=starts.every(i=>((b-i)&(t-1))===(b-i));
   if(x%gate||Boolean(x&gate)!==on)throw Error([t,starts,base]);
   checks++;
 }
function valuation(x) {
 if(x%MOD===0n)return ">=150";
 let n=0; while(!(x&1n)){ x>>=1n; n++; } return n;
}
function stats(x){
 let b=0n, odds=0, peak=x, hit=null;
 for(let i=0;i<127;i++){
   if(x===1n&&hit===null)hit=[i,odds,peak.toString()];
   if(x&1n){ b|=1n<<BigInt(i); odds++; x=(3n*x+1n)/2n; }
   else x/=2n;
   if(x>peak)peak=x;
 }
 return {hit,tape:b};
}
for(const [t,starts,expected] of [[127,[0,2,4],6],[127,[0,1,4],8],[27,[0,2,10],12],[27,[0,4,10],15]]){
 const v=valuation(mixed(t,starts,0n));
 if(v!==expected)throw Error([t,starts,v]); console.log(t,starts,v);
}
for(const seed of [27n,127n]){
 const s=stats(seed);
 if((decode(s.tape)&((1n<<127n)-1n))!==seed)throw Error("decode");
 console.log(seed.toString(),s.hit);
}
console.log(checks, "mixed-rule checks passed");

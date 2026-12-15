
const Z=(i)=>1n<<BigInt(i);
const v2=n=>{let r=0;while(n%2===0){n/=2;r++;}return r;};
const pow1=n=>{let a=1n;for(let i=0;i<n;i++)a^=a<<1n;return a;};
let total=0;
for(let D=1;D<=22;D++){
const S=1+Math.floor(Math.log2(D+1)),tab=new Map;
for(let i=0;i<=3;i++)for(let d=0;d<=D;d++)for(let l=1;l<=64;l++){
const key=pow1(d+1)*Z(i) ^ (pow1(d+1)*Z(i+l));
const v=v2(l),m=l>>v;
if(tab.has(key)){
 const [a,b,c,u,k]=tab.get(key);
 if(!(a===i&&m===1&&k===1&&b+2**u===d+2**v&&u%S!==v%S))throw Error("bad parity signature");
 }
tab.set(key,[i,d,l,v,m]);total++;
}}
console.log(JSON.stringify({labels:total}));
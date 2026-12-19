function gcd(a,b){ if(a<0n)a=-a; if(b<0n)b=-b; while(b)[a,b]=[b,a%b];return a; }
function run(){let count=0,exact=0;
for(const M of [2n,4n,8n,16n,32n,64n,256n]){
const F=M*M+1n;
for(let u=1n;u<=64n;u++) for(let v=1n;v<=256n;v++) {
if(gcd(u,v)!==1n)continue;
const Q=u*u+v*v,X=M*(v*v-u*u)-2n*u*v,Y=v*v-u*u+2n*M*u*v,g=gcd(gcd(X,Y),Q), d=Q/g;
for(let a=2n;a<=9n;a++){
const m=1n<<a;
const actual=d%2n===1n&&(X/g-M*d)%m===0n&&(Y/g-d)%m===0n;
const pred=v%2n===1n&&u%(m/2n)===0n;
if(actual!==pred) throw Error('precision');
if(pred&&g!==gcd(Q,u-M*v))throw Error('cancellation');
count++;
}}
}
for(const M of [2n,4n,8n,16n,32n,64n,256n,65536n]){
const F=M*M+1n;
for(let a=2n;a<=42n;a++){
const u=1n<<(a-1n);
// chart t in [1/32,1/16], and interval lies within wedge for M>=2.
const low=16n*u, high=32n*u; let r=((-M*u)%F+F)%F;
if(r%2n===0n)r+=F;
const stride=2n*F, v=low+(r-low%stride+stride)%stride;
if(v>high)continue;
if(gcd(v,u)!==1n||gcd(v*v+u*u,u-M*v)!==F)throw Error('witness');
const d=(v*v+u*u)/F;
if((v*v+u*u)<3n*257n*u*u){
 if(v-stride>=low|| d<257n*u*u/F)throw Error('certificate'); exact++;
}
}
}
return {count,exact};}

console.log(run());

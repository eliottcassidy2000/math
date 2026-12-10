const eq=(x,y)=>{if(JSON.stringify(x)!==JSON.stringify(y))throw Error(JSON.stringify([x,y]));};
function isqrt(x){if(x<2n)return x;let r=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){const q=(r+x/r)/2n;if(q>=r)return r;r=q;}}
const f=x=>(x*x*x-x)/6;
const small={TT:new Set(),TD:new Set(),DD:new Set()};
function isp(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
function pp(n){for(let p=2;p<=n;p++)if(n%p===0){if(!isp(p))return false;let x=n;while(x%p===0)x/=p;return x===1;}return false;}
for(const type of Object.keys(small))for(let x=-1;x<=7;x++)for(let y=-1;y<=7;y++){
 const admiss=(t,v)=>t==="T"?v>=1:v%3===2||v===-1;
 if(x+y<=6&&admiss(type[0],x)&&admiss(type[1],y)&&pp(f(x)+f(y)))small[type].add(f(x)+f(y));
}
for(const [k,v] of Object.entries({TT:[2,4,5,8,11],TD:[2,4,5,11],DD:[2]}))eq([...small[k]].sort((a,b)=>a-b),v);
let cases=0;
const survivors=[];
for(const [a,p,h] of [[1,11,-1],[1,13,-1],[1,23,-1],[6,11,1],[6,23,1]]){
 let u=1n;
 for(let j=1;j<=300;j++){
  u*=BigInt(p);cases++;
  const z=h<0?BigInt(24-p)*(u*u/BigInt(p))+4n:BigInt(4*p-36)*u*u+4n;
  if(z%3n)continue;
  const d=isqrt(z/3n),s=BigInt(a)*u;
  if(3n*d*d!==z||d>s+2n||(d+s)%2n)continue;
  survivors.push([a,p,j,Number((s+d)/2n),Number((s-d)/2n)]);
 }
}
eq(survivors,[[1,11,1,9,2],[1,13,1,10,3],[1,23,1,13,10],[6,11,1,42,24]]);
const v=(x,p)=>{let j=0;while(x%p===0n){x/=p;j++;}return j;};
let unitTests=0;
for(const [L,p] of [[143,11],[143,13],[23,23],[968,11]]){
 const l=BigInt(L),q=BigInt(p);let s=1n,t=l+3n;
 for(let m=1;m<=301;m+=2){
  eq(v(s,q),v(BigInt(m),q));
  if(m>1&&s<=BigInt(m))throw Error("growth");
  [s,t]=[t,(l+2n)*t-s];unitTests++;
 }
}
for(const [M,y0] of [[429,7],[69,3]])for(let y=1;y<=y0;y++){
 const z=BigInt(M*y*y+4),x=isqrt(z);
 eq(x*x===z,y===y0);
}
const no=[];
for(const p of [2,3,5]){let x=1;const a=[];for(let k=1;k<=18;k++){x=x*p%27;if(x===19)a.push(k);}no.push([p,a]);}
eq(no,[[2,[12]],[3,[]],[5,[6]]]);
console.log({small:Object.fromEntries(Object.entries(small).map(([k,v])=>[k,[...v].sort((x,y)=>x-y)])),cases,unitTests,survivors});
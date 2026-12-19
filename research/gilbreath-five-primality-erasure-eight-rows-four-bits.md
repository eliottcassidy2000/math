# Five-site erasure certificate: eight off-wall rows and four extra bits

Keep the measured eight off-wall color rows, source residues, starting prime and cap of the [wheel-free row-83 reset](https://github.com/eliottcassidy2000/math/blob/bb996acd094914e8163a37f6d441994a873d15cc/research/gilbreath-four-site-wheel-nine-color-rows-full-reset.md). The exact primality tests at {8,14,16,17,19} tolerate any one missed test if one also reads the 2's bit at (append, depth) **(17,10), (22,11), (25,11), (29,13)**. This saves one full measured row over the [previous erasure certificate](https://github.com/eliottcassidy2000/math/blob/435d18dd223415fcd06dba0e03b77d2c15d8f993/research/gilbreath-four-site-wheel-nine-color-rows-full-reset.md#one-extra-bit-reduces-the-site-budget-and-protects-the-erasure-bank). The extra bits are not themselves subject to erasure. The verified wall through depth 83 and the wheel-free off-wall reset imply the rest by XOR.

Within the fixed append-84 startup verifier, allowing extra bits only at off-wall depths 9 through 13, four is also necessary. A tested bank must hit the disagreement mask of every bad prefix. Starting with concrete masks, find a minimum hitting set; test it in all five erasure cases. A surviving bad prefix adds a new real disagreement mask. Keeping one representative trajectory per exact state suffices to obtain these masks: the state fixes the future and preserves the history flag. At termination there are 18 retained masks with hitting number four, and the four-bit bank passes all erasures. This lower bound is for the local startup verifier; the bad prefixes are not asserted to extend to the complete measured suffix. Parity bits offer no extra constraint because source parity fixes every later parity bit. Primality is exact here using the odd prime divisors through 37: all marks are odd and bounded by 3+72·19.

```js
const answer=(()=>{
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=100, P=[3,5,7], actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};

const pp=[3,5,7,11,13,17,19,23,29,31,37], sites=[8,14,16,17,19], menu=[];
for(let n=11;n<=84;n++)for(let j=9;j<=13;j++)if(j<n-1)for(let b of [2,4])menu.push([n,j,b]);
const menuAt=Array.from({length:85},()=>[]);
menu.forEach(([n,j,b],i)=>menuAt[n].push([j,b,1n<<BigInt(i)]));
function find(drop,B){
 let data=[],live=[{d:[],p:3,bad:false,dis:0n}];
 for(let n=1;n<=84;n++){
  data=step(data,actual[n-1]);let next=new Map();const checks=sites.includes(n)&&n!==drop;
  for(let {d,p,bad,dis} of live)for(let u=data[0]&7||8;u<=36;u+=8){
   let mark=p+2*u;if(checks&&pp.some(q=>mark!==q&&mark%q===0))continue;
   const f=step(d,u).slice(0,84);
   if(f.some((x,j)=>j&&j<=8&&n!==j+1&&((x^data[j])&7)))continue;
   let mask=0n;for(let [j,b,bit] of menuAt[n])if((f[j]^data[j])&b)mask|=bit;
   if(mask&B)continue;
   const H=bad||f.at(-1)>1, phase=n<19?mark:0,k=String.fromCharCode(...f)+"|"+phase+"|"+Number(H);
   if(!next.has(k))next.set(k,{d:f,p:phase,bad:H,dis:dis|mask});
  }
  live=[...next.values()];
 }
 return live.filter(x=>x.bad).map(x=>x.dis);
}
const wt=m=>{let k=0;for(;m;m&=m-1n)k++;return k;};
let masks=[];
function add(s){if(!masks.some(m=>(m&s)===m)){masks=masks.filter(m=>(m&s)!==s);masks.push(s);}}
for(let d of sites) for(let m of find(d,0n))add(m);
function choose(){
 const e=masks.slice().sort((a,b)=>wt(a)-wt(b));let best=Infinity,ans=0n;const seen=new Set();
 function go(s,k){
  if(k>=best||seen.has(s))return;seen.add(s);
  let m=e.find(x=>!(x&s));
  if(m===undefined){best=k;ans=s;return;}
  for(let x=m;x;x&=x-1n)go(s|(x&-x),k+1);
 }
 go(0n,0);return ans;
}
for(let k=0;k<40;k++){
 if(masks.includes(0n))return {impossible:true,k};
 const B=choose();let visits=sites.flatMap(d=>find(d,B));
 if(!visits.length)return {bits:menu.filter((_,i)=>B>>BigInt(i)&1n),k,masks:masks.length,witnessMasks:masks.map(String)};
 for(let m of visits)add(m);
}
return {unfinished:masks.length};
})();
if(JSON.stringify(answer.bits)!=="[[17,10,2],[22,11,2],[25,11,2],[29,13,2]]"
 ||answer.masks!==18)throw Error("wrong startup optimum");
console.log(answer.bits);
```

This finite certificate does not derive the supplied colors from the prime configuration.

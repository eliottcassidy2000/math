# Rule 150 singleton: exact first occurrence of every spatial word

Extending the [sharp Rule 90 singleton probe](https://github.com/eliottcassidy2000/math/blob/62e9feff778ff9e2d835f01864c04019c13d9e6a/research/hadamard-rule90-sharp-impulse-rule-identification-horizon.md) to Rule 150, the following dyadic recursion computes the exact birth row of any finite word, or determines it never appears. The spatial position is free and need not be stationary. This goes beyond the [six four-word languages](https://github.com/eliottcassidy2000/math/blob/2f993c017179383172b2ea77358bfde9f351e168/research/rule150-four-word-spatial-language-six-states.md) by tracking every word separately and keeping its earliest time.

## Proof

In a row at time 2t+e, mark the parity p of the requested word's starting position. For e=0 all odd sites must be zero, and even sites directly give the contiguous low word. For e=1 odd sites give c_j, and each even site is c_{j−1} XOR c_j. Interior even sites test consistency. At any exposed border, the known neighboring odd site uniquely determines the missing endpoint of the low word. Thus a nonempty compatible target of length k≥5 yields exactly one low word for each of the four choices (e,p), or the choice is impossible. That low word has length at most ceil(k/2)+1<k. Its own occurrence anywhere lifts to precisely that marked high alignment. Consequently the first time is the minimum of 2·(low birth)+e over all valid choices. Empty candidate sets are never born. The exhaustive base k≤4 is available by row 3 by the explicit four-word proof. This is an exact recursion for a prescribed word, not a general bound on fixed-seed stationary time.

At width 16 exactly **316** of the 65,536 words ever appear; the last 12 are born on row 23. For widths 3 to 16 the respective last birth rows are 2,3,5,7,11,11,11,15,23,23,23,23,23,23. A translation-invariant local rule can be compared against this reference by looking only at its differing table entries; the last possible first difference is one update after the last birth.

## Replay

```js
function setup(){

const base=new Map();
for(let k=1;k<=4;k++){
 let u=1n, M=(1n<<BigInt(k))-1n;
 for(let t=0;t<4;t++){
  let a=u<<BigInt(k-1);base.set("0".repeat(k),0);
  while(a){const s=Array.from({length:k},(_,j)=>String(a>>BigInt(j)&1n)).join("");if(!base.has(s))base.set(s,t);a>>=1n;}
  u^=u<<1n^u<<2n;
 }
}
function pre(w,p,e){
 const A=new Map(),E=[];
 for(let j=0;j<w.length;j++){
  const k=(p+j)>>1,b=Number(w[j]),o=(p+j)&1;
  if(!e){if(o&&b)return null;if(!o)A.set(k,b);}
  else if(o)A.set(k,b);else E.push([k-1,k,b]);
 }
 for(const [u,v,b] of E){
  if(A.has(u)&&A.has(v)){if((A.get(u)^A.get(v))!==b)return null;}
  else if(A.has(u))A.set(v,A.get(u)^b);
  else if(A.has(v))A.set(u,A.get(v)^b);
  else throw Error("no known endpoint");
 }
 return [...A.entries()].sort((a,b)=>a[0]-b[0]).map(x=>x[1]).join("");
}
const memo=new Map();
function first(w){
 if(w.length<=4)return base.get(w)??Infinity;
 if(memo.has(w))return memo.get(w);
 let t=Infinity;for(let e=0;e<2;e++)for(let p=0;p<2;p++){const v=pre(w,p,e);if(v!==null)t=Math.min(t,2*first(v)+e);}
 memo.set(w,t);return t;
}
return first;
}
const first=setup();
let verified=0;
for(let k=1;k<=14;k++){
 const mask=(1n<<BigInt(k))-1n,M=new Map([["0".repeat(k),0]]);let u=1n;
 for(let t=0;t<128;t++){
  let z=u<<BigInt(k-1);
  while(z){const s=(z&mask).toString(2).padStart(k,"0").split("").reverse().join("");if(!M.has(s))M.set(s,t);z>>=1n;}
  u^=u<<1n^u<<2n;
 }
 for(let m=0;m<(1<<k);m++){const s=m.toString(2).padStart(k,"0");if((M.get(s)??Infinity)!==first(s))throw [k,s];verified++;}
}
if(verified!==32766)throw verified;
```

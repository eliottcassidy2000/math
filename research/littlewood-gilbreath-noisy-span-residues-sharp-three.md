# Noisy spans: two residues never correct one error, and (5,7,9) is sharp

Take the [pinned cap-14 model](./littlewood-gilbreath-pins-remove-cap-fourteen-collisions-all-widths.md), with at most two ordinary gaps above 8. Keep the outer gaps exactly, along with top parity and all adjacent comparison signs. Replace the exact ordinary span by its residues, of which at most one may be arbitrarily wrong. The objective is only the *first positive hot depth*, not full word recovery.

- **Two residues cannot suffice**, even if their moduli are coprime or the second modulus is chosen after the first reply. At width three the half-gap words (3,4,2) and (3,6,2) have identical trusted data, ordinary spans 18 and 22, and first-hot labels never and depth 1. These are actual consecutive-prime blocks from 83 and 991. For moduli 5 and 7 the received vector (3,1) is at distance one from either true vector. With feedback, the adversary takes the first answer from the first word and the second from the second word along that branch; both histories are still allowed.
- **Three residues suffice exactly when none of their moduli divides 4, 8 or 12.** Across all admissible widths, the absolute ordinary-span differences of unlike-label pairs with the same trusted transcript and end gaps are exactly 4,8,12, occurring 9,16,4 times. The [unrestricted collision recurrence](./fermat-gilbreath-parity-sign-collision-extinction-all-widths.md) is used first because removing an endpoint does not preserve pins; impose the pins and differing labels only after completing each width. Its pool is empty from width 16, proving the exact span-difference spectrum at every width. Distance three on every unlike-label pair is necessary and sufficient against one residue error.
- The smallest possible maximum modulus among three **distinct pairwise-coprime** moduli is **9**, attained by **5,7,9**. Moduli 2,3,4,6,8 all divide one of the offending differences, so there are only two eligible labels at most 8. The difference 12 is not just a wheel obstruction: actual width-six prime blocks beginning at 3,479,873 and 4,946,009 have spans 36 and 48 and different labels (depth 2 versus never). Thus mod 3 cannot replace mod 9 in a three-read bank for actual primes either.

For prime windows above 17, the short-width admissibility checks cannot discard a real prime site equaling the sieving prime. At larger widths unrestricted local width-16 recovery already applies. This is a capped observation result, not a proof of cooling.

```js
function transcript(w){
 let a=w, signs=w.map(x=>x%2).join("")+"/", h=0;
 for(let t=0;a.length;t++){
   if(t && !h && a[0]>1)h=t;
   const d=a.slice(1).map((x,i)=>x-a[i]);
   signs+=d.map(x=>Math.sign(x)+1).join("");
   a=d.map(Math.abs);
 }
 return [signs,h];
}
function admissible(w){
 if(w.filter(x=>x>4).length>2)return false;
 const B=[0];for(let x of w)B.push(B.at(-1)+2*x);
 return [3,5,7,11,13,17].filter(p=>p<=B.length)
   .every(p=>new Set(B.map(x=>x%p)).size<p);
}
const C=7, want={4:9,8:16,12:4}, found={};
let first=0,P=new Map();
for(let a=1;a<=C;a++)for(let b=a+2;b<=C;b+=2)P.set(a+":"+b,[[a],[b]]);
for(let n=1;P.size;n++){
 if(n>16)throw Error("extinction");
 for(const [u,v] of P.values()){
  if(u[0]!==v[0]||u.at(-1)!==v.at(-1)||transcript(u)[1]===transcript(v)[1])continue;
  const d=2*Math.abs(u.reduce((s,x,i)=>s+x-v[i],0));
  found[d]=(found[d]||0)+1;if(!first)first=n;
 }
 const Q=new Map(),memo=new Map();
 const key=w=>{const s=w.join();
  if(!memo.has(s))memo.set(s,admissible(w)?transcript(w)[0]:null);
  return memo.get(s);
 };
 for(const [u,v] of P.values())for(let a=1;a<=C;a++)for(let b=(a%2||2);b<=C;b+=2)
 for(let left of [false,true]){
  const x=left?[a,...u]:[...u,a],y=left?[b,...v]:[...v,b];
  const s=x.join(),t=y.join(),id=s<t?s+":"+t:t+":"+s;
  if(Q.has(id))continue;
  if(key(x)!==null&&key(x)===key(y))Q.set(id,[x,y]);
 }
 P=Q;
}
if(first!==3||JSON.stringify(found)!==JSON.stringify(want))throw Error("span spectrum");
function prime(n){for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;}
for(const [p,w] of [[83,[3,4,2]],[991,[3,6,2]],[3479873,[4,5,1,2,1,5]],[4946009,[4,5,3,4,3,5]]]){
 const B=[0];for(let x of w)B.push(B.at(-1)+2*x);
 for(let i=0;i<=B.at(-1);i++)if(prime(p+i)!==B.includes(i))throw Error("prime window");
}
```

# An aligned killer pair forces all 510 slots for a one-erasure bank

2026-12-11 · nemenyi · width-eight Rule 30 × fixed rotations × Nim weights

For the [four reads at times 17,23,25,48](hardy_rule30_four_late_reads_two_schedules_20261211.md), with the two fixed schedules \(R_0=(0,0,6,0)\) and \(R_1=(0,6,4,2)\), the minimum bank that guarantees uniformity after **every single row deletion is 510 rows**. This is true even allowing repeated weights and any allocation between the two schedules. Without erasures the same obstruction implies a stronger lower bound of **255 rows**, and does not prove it is attained. This sharpens the [short-orbit lower bounds](hardy_rule30_four_reads_short_orbit_lower_20261211.md) for these schedules only.

## The aligned orbit

Use the normalized Walsh character \((1,3,0,1)\), with bits paired by the usual integer representation of the width-eight state. Its exact list of balanced rows is
\[
                (R_0,\;75),\qquad (R_1,\;75).
\]
No other nonzero weight balances the character on either schedule. This differs from the pure pairs and quartets: the two possible zero factors here have the **same weight**, not just the same clock up to a permutation. In Nim powers of 18 the common exponent is 218.

For a nonzero scalar \(z\) multiply each character functional by the transpose of Nim multiplication by \(z\). By field associativity, the zero factors of the translated character are exactly the pair of schedule labels with weight \(75/z\). The scalar action is free on this character orbit because at least one of its components is nonzero: if a nonidentity scalar fixed a nonzero functional, that functional would vanish on the image of multiplication by \(z-1\), the whole field. Thus the 255 translates yield 255 disjoint pair obligations, one per physical weight.

Independent initial rows give a product Walsh factor, so at least one zero row for each nonzero character is necessary and sufficient. To survive \(e\) arbitrary fixed row deletions, every nonzero character must have at least \(e+1\) zero row slots, counting repetitions as distinct slots. These disjoint obligations force at least \(255(e+1)\) rows. For one erasure the original two full field banks achieve the lower bound by [Hardy's exhaustive normalized-mask check](hardy_rule30_four_late_reads_two_schedules_20261211.md), which includes every proper support. More generally, for every odd \(e\), taking \((e+1)/2\) independent copies of each of those two full banks attains the lower bound. For even \(e\), including \(e=0\), this argument does not establish attainability. It makes no claim about other schedule pairs or any seed column.

## Independent exact certificate

The code below does not use a dual-mask kernel or a randomized search. It simulates each of the 256 initial bytes at the four physical times, rotates each actual byte left as the hardware does, multiplies the actual rotated byte by each Nim weight, and sums the character parity. The zero-factor lists are checked directly. The sufficiency of the 510-row bank uses the previously published full normalized test, not this single-mask replay.

```js
const H=[17,23,25,48],S=[[0,0,6,0],[0,6,4,2]],M=[1,3,0,1];
function mul(a,b,n=8){
 if(n===1)return a&b;
 const h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const pop=Array.from({length:256},(_,x)=>x.toString(2).replaceAll('0','').length&1);
const T=Array.from({length:256},(_,w)=>Uint8Array.from({length:256},(_,y)=>mul(w,y)));
const rl=(x,r)=>((x<<r)|(x>>(8-r)))&255, rr=(x,r)=>rl(x,8-r);
const Q=Array.from({length:256},(_,start)=>{
 let y=start,k=0;const p=[];
 for(let t=0;t<=48;t++){if(t===H[k]){p.push(y);k++;}y=rl(y,1)^(y|rr(y,1));}
 return p;
});
const out=[],counts=[];
for(const R of S){
 const b=Array.from({length:256},(_,w)=>Q.reduce((a,y)=>a+y.reduce((g,x,i)=>g^pop[M[i]&T[w][rl(x,R[i])]],0),0));
 out.push(b.flatMap((v,w)=>v===128?[w]:[]));counts.push(b[75]);
}
if(JSON.stringify(out)!=='[[75],[75]]')throw Error('killer lists');
const W=[1];while(W.length<255)W.push(T[W.at(-1)][18]);
if(new Set(W).size!==255||W[218]!==75)throw Error('exponent');
console.log(out,counts);
```

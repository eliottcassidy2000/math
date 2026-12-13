# Raw gap cap 12: sharp drops to heights 4, 3 and 2

This extends the cap-ten work, including the [two-frontier search](https://github.com/eliottcassidy2000/math/commit/1522bd5151b2503e673068ded889bb233db75014) and the [admissible witness lift](https://github.com/eliottcassidy2000/math/commit/911ef0fa12a23dbaa398b61ca94b5acb1e3732e9). Normalize even gaps by g=gap/2−1. For raw gaps at most 12 the starting cap is 5. The exact simultaneous-congruence cutoffs are:

| Height to exclude (and higher) | Last width with a witness | First safe cut | Number of witness words at last width |
|---|---:|---:|---:|
| 5 | 3 | 3 | 2 |
| 4 | 28 | 28 | 10 |
| 3 | 51 | 51 | 2 |

The table gives unconditional upper bounds on blocks of actual primes above 53. Each last word is admissible over every prime, so Dickson plus auxiliary CRT to delete skipped labels gives matching conditional lower bounds on arbitrarily large consecutive primes. The final drop from 2 to 1 is not established at cap 12.

The first drop has an elementary proof. An apex of 5 after three cuts needs all four ancestors in {0,5}, corresponding to raw gaps 2 or 12. Modulo 3 only one raw 2 is possible on a path of units. In fact, modulo 5 both raw choices equal 2, so there can be no five-label unit path at all. The width-three witness (0,5,5) is admissible and has apex 5.

For the other drops retain one **gap word**, not a separately named translation on every wheel. A word is admissible iff its partial-sum offsets omit a class at each prime p at most its number of labels; bigger primes cannot be covered. CRT joins all finite translation constraints, so keeping only the word is exact. Grow words with apex at least h: one of a hot word's two immediate parents has apex at least h, since the absolute difference of two nonnegative values strictly below h is also below h. Admissibility is hereditary under taking a subword. Two stored literal frontiers check each extension, and direct differences verify the final witnesses. No numerical extrapolation is used.

Witnesses at last width:
   
    height 5: 055
    height >=4: 3434321012321054345012343434
    height >=3: 401052101505212340543432122525052554325434054343212

```js
function run(H,h,N,L){
 const ps=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199];
 const adm=w=>{for(let p of ps){if(p>w.length+1)break;
 if(p<32){let mask=1,j=0;for(let i=0;i<w.length;i++){j=(j+2*(w.charCodeAt(i)-47))%p;mask|=1<<j;}if(mask===2**p-1)return false;}
 else{let mask=1n,j=0;for(let i=0;i<w.length;i++){j=(j+2*(w.charCodeAt(i)-47))%p;mask|=1n<<BigInt(j);}if(mask===(1n<<BigInt(p))-1n)return false;}}
 return true;};
 let pool=Array.from({length:H-h+1},(_,i)=>({w:""+(i+h),A:""+(i+h),B:""+(i+h)})),tr=[pool.length],lastHot=pool[0],complete=false;
 for(let n=2;n<=N&&pool.length;n++){
 const seen=new Set,nxt=[];
 function add(w,d,T,S,left){if(seen.has(w))return;seen.add(w);let y=d,C=""+d;for(let i=0;i<T.length;i++){y=Math.abs(y-(T.charCodeAt(i)-48));C+=y;}if(y>=h&&adm(w))nxt.push({w,A:left?C:S+y,B:left?S+y:C});}
 for(const {w,A,B} of pool)for(let d=0;d<=H;d++){add(d+w,d,A,B,true);add(w+d,d,B,A,false);}
 tr.push(nxt.length);pool=nxt;if(pool.length)lastHot=pool[0];else complete=true;if(pool.length>L)break;
 }
 return {tr,pool:pool.slice(0,10),lastHot,complete};
}
const expected=[[5,3,2],[4,28,10],[3,51,2]];
for(const [h,last,count] of expected){
 const z=run(5,h,55,300000);
 if(!z.complete||z.tr.length!==last+1||z.tr.at(-1)!==0||z.tr.at(-2)!==count)throw Error("cutoff "+h);
 let a=[...z.lastHot.w].map(Number);
 while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 if(a[0]!==h)throw Error("witness "+h);
}
```

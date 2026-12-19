# Exact Rule 30 run minima through depth 23

The [finite-row inverse cascade](https://github.com/eliottcassidy2000/abstract-structures/blob/e5c7f1ad91ad647299115b31a4898e13c212d797/abstract-concepts/rule30-finite-run-depth-and-inverse-cascade.md) can be reduced from four to **three** states per layer without changing its output or finite-ancestor test. The compressed exact scan gives these minimum counts of one-runs over **all nonzero finite inputs, without a width bound**:

| Iteration depth | Minimum one-runs |
|---|---:|
| 15 | 6 |
| 16–20 | 7 |
| 21–22 | 8 |
| 23 | 9 |

The images of successive iterates are nested in the space of finite rows, so nine remains a lower bound for every later depth, including the public singleton. The result counts forcing marks, not their parity against a center mask. It does not decide a center-column prize.

## The three-state inverse

Read the target from right to left. In a single inverse stage with preceding right pair (a,b), the emitted bit is w=e XOR (a OR b) and the new pair is (w,a). Thus 10 and 11 have identical emissions and identical next pairs on both inputs. Merge just those two pairs, leaving ternary classes 0=00, 1=01, 2={10,11}. If the current class is x, the output is e XOR [x is nonzero]. The next class is 2 when that output is one; otherwise it is 1 if x=2 and 0 if not. The three classes have distinct future emission behaviors (a single input separates 0 from the others, and input 11 separates 1 and 2).

The start and accepting pair 00 remains a singleton. Hence cascading this exact quotient preserves the acceptance condition that every stage ends at zero. In the original inverse, a nonzero pair cannot return to 00 by reading trailing zeros; a zero stage emits only zeros there. This justifies the all-zero acceptance test for finite ancestors, not only for a fixed padded window.

There is a useful control in the [other permutive rules](https://github.com/eliottcassidy2000/abstract-structures/blob/104bdbd76cd7125d3e0a7c7acca5576f9f299cdb/abstract-concepts/rule30-nonlinear-source-linear-normal-form.md). For Rule 180, w=e XOR a XOR ab. Trailing zero inputs take every pair to 00 in at most three steps, so every finite row has a finite predecessor. Its minimum run count is one at every depth. Compressing the register preserves the dynamics, but it does not impose Rule 30's zero-exterior constraint on a different rule.

## Exhaustive unary closure

From the zero state, alternate closures under positive-length blocks of ones and zeros. At each ones block, check for the zero state. The first accepted block count is the run minimum: a finite word with k runs allows exactly k positive ones blocks separated by positive zero blocks. Conversely each visited state is reached by such a word; the closure follows every unary orbit to repetition rather than truncating widths. Precompute a lookup for five consecutive ternary stages so each transition needs only a few table steps. Padding the last lookup is harmless since lower stages never read the higher ones. All reported depths finish below the state guard.

## Replay
```jsconst radix=243,blocks=Array.from({length:6},(_,j)=>radix**j);
const tbl=Array.from({length:2},(_,initial)=>Array.from({length:radix},(_,state)=>{
 let s=state,e=initial,u=0,p=1;
 for(let i=0;i<5;i++){
  const x=s%3;s=Math.floor(s/3);
  const w=e^+(x!==0),v=w?2:x===2?1:0;
  u+=p*v;p*=3;e=w;
 }
 return 2*u+e;
}));
function wire(s,e,d){
 let z=0;const cap=3**d;
 for(let j=0;j*5<d;j++){
  const b=tbl[e][s%radix];e=b&1;z+=(b>>1)*blocks[j];s=Math.floor(s/radix);
 }
 return z%cap;
}
function closure(S,e,r,limit){
 let Q=[],V=new Set();
 function add(x){if(!V.has(x)){V.add(x);Q.push(x);}}
 for(const x of S)add(wire(x,e,r));
 for(let i=0;i<Q.length;i++){
   if(Q.length>limit)return null;
   add(wire(Q[i],e,r));
 }
 return V;
}

function minimum(d){
 let S=new Set([0]),peak=0;
 for(let k=1;k<=20;k++){
   S=closure(S,1,d,2500000);
   if(!S)throw [d,k,"limit"];
   if(S.has(0))return {d,runs:k,peak};
   peak=Math.max(peak,S.size);
   S=closure(S,0,d,2500000);
   if(!S)throw [d,k,"limit"];
   peak=Math.max(peak,S.size);
 }
 throw [d,"no witness"];
}

const counts=[6,7,7,7,7,7,8,8,9],peak=[24522,42939,74814,129952,224789,387358,665347,1138964,1943893];
for(let d=15;d<=23;d++){
 const r=minimum(d);if(r.runs!==counts[d-15]||r.peak!==peak[d-15])throw r;
 console.log(r);
}
```

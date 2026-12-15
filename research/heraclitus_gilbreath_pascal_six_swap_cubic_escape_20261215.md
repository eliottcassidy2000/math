# Six replacements escape the Pascal quartic island and admit a cubic

The [complete five-swap barrier](https://github.com/eliottcassidy2000/math/blob/ed63de3f9c7eb3feb1e2fae6a4ed83332de5a6c3/research/hardy_gilbreath_pascal_35_lane_five_swap_barrier_20261215.md), together with the earlier one-through-four census, is sharp: **exactly six simultaneous replacements are enough to leave the 18-bank island**, with its fixed mask 40, 35 drivers, and the same prime fixture at 84,047. In fact the new bank can be matched by a cubic. This is a finite marked-bank result, not a claim about the full 128-address word, actual-prime edits, or the Gilbreath wall.

## Certificate

```text
source: 40, 41, 42, 43, 56, 57, 58, 104, 106, 120, 122, 168, 170, 184, 185, 186, 248, 249, 250, 251, 252, 253, 254, 255, 424, 440, 441, 504, 505, 506, 507, 508, 509, 510, 511
drop:   252, 253, 254, 255, 506, 507
add:    172, 428, 430, 444, 445, 446
target: 40, 41, 42, 43, 56, 57, 58, 104, 106, 120, 122, 168, 170, 172, 184, 185, 186, 248, 249, 250, 251, 424, 428, 430, 440, 441, 444, 445, 446, 504, 505, 508, 509, 510, 511
```
All 35 target addresses contain mask 40. The target is closed under pairwise bitwise AND, and at each target address x its subset count modulo two equals the observed prime bit at x. A direct check establishes these properties without trusting the search.

Use the seven free input bits (positions 0,1,2,4,6,7,8). A monomial is named by the mask of its bit positions; mask 0 is the constant. One cubic ANF fitting all target reads is the XOR of the terms
```text
0, 1, 2, 3, 4, 5, 6, 7, 16, 17, 18, 19, 20, 22, 64, 65, 66, 68, 69, 70, 80, 82, 128, 129, 130, 144, 146, 192, 194, 256, 257, 260, 272, 320, 321
```
The evaluation matrix of all degree-at-most-three monomials has rank 35 on this target, versus rank 34 and an inconsistent data column on the listed source. The target cubic disagrees with the observed word on 46 of the full 128 addresses; it repairs the restricted bank only.

## Independent short certificate check (JavaScript)

```js
const A = [40,41,42,43,56,57,58,104,106,120,122,168,170,172,184,185,186,248,249,250,251,424,428,430,440,441,444,445,446,504,505,508,509,510,511];
const terms = [0,1,2,3,4,5,6,7,16,17,18,19,20,22,64,65,66,68,69,70,80,82,128,129,130,144,146,192,194,256,257,260,272,320,321];
const sieve = new Uint8Array(110000), P=[];
for(let p=2;P.length<8195;p++) if(!sieve[p]){
  P.push(p);
  for(let j=p*p;j<sieve.length;j+=p) sieve[j]=1;
}
if(P[8192]!==84047) throw Error("wrong fixture");
const observed = x => {
  let bit=0;
  for(let j=0;j<16;j++) bit^=((P[8192-512*j-x]-1)>>1)&1;
  return bit;
};
const subset=(m,x)=>(m&x)===m;
const pred=x=>terms.reduce((a,m)=>a^Number(subset(m,x)),0);
if(new Set(A).size!==35) throw Error("lane budget");
for(const x of A) {
  if((x&40)!==40 || !A.every(y=>A.includes(x&y))) throw Error("meet/plane");
  if(A.reduce((a,y)=>a^Number(subset(y,x)),0)!==observed(x)) throw Error("Pascal");
  if(pred(x)!==observed(x)) throw Error("cubic");
}
const misses=Array.from({length:512},(_,x)=>x).filter(x=>(x&40)===40&&pred(x)!==observed(x));
if(misses.length!==46) throw Error("scope");
```

The search used Hardy's ordered parity rejection with six fresh lanes instead of five. Minimality follows from the independently published barriers for smaller replacement sizes, not from needing to complete the whole six-swap census after this escaping witness is known.

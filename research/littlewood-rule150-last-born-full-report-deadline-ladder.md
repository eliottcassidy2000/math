# Every nonperiodic last-born Rule 150 word has the same report clock

For dyadic B≥2 and width B+3≤n≤2B+1, the last Rule 150 singleton words are born on row 3B−1. Except for the period-three word when it is in this cohort, their **entire subsequent occurrence-count sequences are identical**, not just their first birth and return from [Cauchy's theorem](https://github.com/eliottcassidy2000/math/blob/6db0f989a14997073e3d46b95caa8ea4a07906ea/research/cauchy-rule150-last-born-word-spatial-redundancy.md):

    N_w(t) = 0                      if t is not −1 mod B;
    N_w(t) = N_0101(floor(t/B))     otherwise.

The base quadruple in the coarse row can equivalently be 1010 by reflection. This makes the deadline for obtaining d total site reports exactly B·u(d) in update numbers, where u(d) is the smallest u such that the sum of N_0101(q) over 0≤q<u reaches d. In particular the first deadlines (in units of B) are:

| Reports d | 1–2 | 3 | 4–5 | 6–11 | 12–14 | 15–20 |
|---|---:|---:|---:|---:|---:|---:|
| Earliest update / B | 3 | 4 | 7 | 11 | 12 | 15 |

For t wrong site reports and e flagged erasures take d=2t+e+1. This concerns the nonperiodic final entries on the known public orbit, not unvisited truth-table entries, a periodic last-born entry, or any Rule 30 prize. A width with no periodic final entry gets the whole final-cohort deadline.

## Why the entire clock descends

Use the same two cohorts as the first-return proof. Type A at scale B consists of the final births at row 3B−1, widths B+3 through 2B+1. Type C at scale B consists of nonperiodic births at row 3B/2−1 at width B+2. The [four-chart overlap theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/256d0cca2e969688767fa5a82c69e1b5cc00a55f/abstract-concepts/rule150-singleton-all-width-spatial-word-inventory.md) makes a nonperiodic word in these cohorts a unique odd-chart image (the exterior and one-boundary-bit cases have already appeared). A chart preserves its exact occurrence count on an odd row and contributes zero on an even row. A period-three parent would yield a period-three child, so no periodic parent enters the nonperiodic case.

At B=2, type C is the width-four pair 0101/1010. The two nonperiodic type-A words at width five are 10111 and 11101; directly inverting their odd chart gives 1010 and 0101. At larger B, the type-C parent is type C at B/2. Its clock therefore uses the residue −1 modulo B/2 at scale B. A type-A parent is either type A at B/2 or type C at B by the proved first-birth cases. Both then use residue −1 modulo B/2 at the parent time, giving residue −1 modulo B in the fine time. This establishes all occurrence counts, with no assumption on behavior after the first return. The base N_0101 is the B−E output of the [five-counter register](https://github.com/eliottcassidy2000/math/blob/ee415a61299cec3ff789f0e05d0c49974bb1fbfd/research/rule150-half-scale-four-tile-five-counter-word-counts.md).

The replay checks 86,800 word/time counts. A finite report deadline specifies an update, one greater than the row holding its last input neighborhood.

```js

function inverse(w,s){
 const x=[];for(let i=0;i<w.length;i++)if((i+s)&1)x.push(Number(w[i]));
 if(!s)x.unshift(Number(w[0])^x[0]);
 if(!((w.length-1+s)&1))x.push(Number(w.at(-1))^x.at(-1));
 let run="",l=s===0?1:0;
 for(let i=0;i<w.length;i++){
  const j=(i+s)>>1,v=(i+s)&1?x[j+l]:x[j+l]^x[j+l-1];run+=v;
 }
 return run===w?x.join(""):null;
}
const spell=(w,n)=>Array.from({length:n},(_,j)=>Number((w>>BigInt(j))&1n)).join("");
const is3=w=>[...w].every((x,i)=>i<3||x===w[i-3]);
function sample(B,n){
 let x=1n,V=new Set(),m=(1n<<BigInt(n))-1n,W=[];
 for(let t=0;t<3*B;t++){
  const Q=new Set();for(let y=x<<BigInt(n-1);y;y>>=1n){const w=y&m;if(w)Q.add(w);}
  for(const w of Q)if(!V.has(w)){V.add(w);if(t===3*B-1)W.push(spell(w,n));}
  x^=(x<<1n)^(x<<2n);
 }
 return W.filter(w=>!is3(w));
}

function reg(t){
 let A=1,B=1,C=0,D=0,E=1;
 for(const b of t.toString(2))if(b==="0")[A,B,C,D,E]=[B+C,B+2*C+D,0,0,B+C];
 else [A,B,C,D,E]=[A,D,B+2*C,B,0];
 return B-E;
}
let tests=0;
for(const B of [2,4,8,16])for(let n=B+3;n<=2*B+1;n++){
 const m=(1n<<BigInt(n))-1n,W=sample(B,n).map(w=>BigInt("0b"+[...w].reverse().join("")));
 let x=1n;
 for(let t=0;t<20*B;t++){
  const cnt=new Map();for(let y=x<<BigInt(n-1);y;y>>=1n){const w=y&m;if(w)cnt.set(w,(cnt.get(w)||0)+1);}
  const v=t%B===B-1?reg(Math.floor(t/B)):0;
  for(const w of W){tests++;if((cnt.get(w)||0)!==v)throw Error([B,n,t]);}
  x^=(x<<1n)^(x<<2n);
 }
}
console.log(tests);

```

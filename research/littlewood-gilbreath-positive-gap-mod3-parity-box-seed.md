# Positive half-gaps and one mod-3 seam sharpen the actual Gilbreath envelope

The [shared-middle parity-box test](https://github.com/eliottcassidy2000/math/blob/07ba33e1b2af1650cec32e71e68ee2816303a5d8/research/fermat-gilbreath-shared-middle-parity-box-ceiling-replay.md) allows zero in every even box. That is safe after the first fold, but discards a constraint on the input row: **every actual half-gap is positive**. Retain this solely when seeding the first fold. Also retain one elementary prime constraint there: two successive half-gaps after the prime 3 must share an admissible initial residue modulo 3. All later folds use the same shared-middle algorithm as before.

## Arithmetic seed

In the initial box with cap h, the smallest nonnegative height is h mod 2 but the smallest positive height is 2−(h mod 2). Thus the possible positive half-gaps are the single parity interval from that minimum to h. If a pair (x,y) starts after the prime 3, the offsets of its three prime labels are 0,2x,2(x+y). Their residues cannot exhaust F₃. The exact condition that some starting phase avoids multiples of 3 is
```
x = 0 mod 3   OR   y = 0 mod 3   OR   x+y = 0 mod 3.
```
This follows by collision of two of the three offsets. Maximize |x−y| over the two positive boxes and those admissible pairs, omitting the mod-3 condition at column zero, which starts at 3. This is a sound upper bound even though different pairs may choose different phases. The later range bound keeps the middle input shared as before, and the age-two read straight from the top still uses the looser original parity boxes. Neither the true folded array nor a gap-equality test is fed into the envelope.

At the two cutoffs the left edge remains certified binary throughout in all shared-middle variants. In the table, wedge means i<3t at positive depth and cold is the first wholly binary upper row:

| Last prime | First-fold rule | Undecided wedge cells | Cold depth |
|---:|---|---:|---:|
| 24,989 | Standard | 1,606,174 | 2,471 |
| 24,989 | Positive gaps | 323,487 | 1,347 |
| 24,989 | Positive gaps and mod 3 | 236,833 | 1,347 |
| 99,991 | Standard | 16,648,656 | 8,675 |
| 99,991 | Positive gaps | 11,285,370 | 7,769 |
| 99,991 | Positive gaps and mod 3 | 10,432,655 | 7,496 |

With one-step-only propagation, positivity delays the first false wall **8→57** on both prefixes but does not make that weaker verifier sufficient. No infinite prime statement follows from this finite comparison. The distinct [five-input and dyadic test](https://github.com/eliottcassidy2000/math/blob/4a183928b3f33686d4ddc989a4650a94849884ec/research/gilbreath-four-five-input-parity-box-actual-wall-199999.md) reaches a larger cutoff and retains fewer undecided cells; the point here is that the improvement comes from the arithmetic seed alone, so the two approaches can be combined.

## A false wall that is already in the input alphabet

Delete 29 from the list of odd primes through 31. This is a synthetic nonconsecutive prime tape, with half-gaps (1,1,2,1,2,1,2,4). Its actual depth-seven left entry is 0. The original boxes report 2 at depth seven, even if the local verifier uses the entire cone: among 24 initial box assignments, exactly four reach height 2. Every one uses a **zero penultimate gap** and last gap 4. Indeed the four tapes are (1,1,a,1,b,1,0,4) with a,b∈{0,2}. Positive seeding kills all four, and already makes the one-step method cold at depth two.

The next distinct sieve question is whether a *single* mod-3 phase can be retained across adjoining first-fold boxes or a wider cone. Pairwise phase feasibility is only a relaxation. Moduli ≥5 cannot constrain three offsets by exhaustion, so a new modulus naturally needs a wider packet rather than another copy of the same pair test.

## Exact JS replay
```js

function sieve(n){const S=new Uint8Array(n),g=[];let p=3;for(let i=2;i*i<n;i++)if(!S[i])for(let j=i*i;j<n;j+=i)S[j]=1;for(let i=5;i<n;i+=2)if(!S[i]){g.push((i-p)/2);p=i;}return [g,p];}
function near(y,l,h){return y<l?l-y:y>h?y-h:(y-l)&1;}
function far(y,l,h){return Math.max(Math.abs(y-l),Math.abs(y-h));}
const C=new Uint8Array(1<<18);
function two(a,b,c){const k=(a<<12)|(b<<6)|c,x=C[k];if(x)return x-1;let h=0;for(let y=b&1;y<=b;y+=2)h=Math.max(h,far(y,a&1,a)-near(y,c&1,c),far(y,c&1,c)-near(y,a&1,a));C[k]=1+h;return h;}
function top(a,b,mod3){let h=-1;for(let x=2-(a&1);x<=a;x+=2)for(let y=2-(b&1);y<=b;y+=2)if(!mod3||x%3===0||y%3===0||(x+y)%3===0)h=Math.max(h,Math.abs(x-y));if(h<0)throw Error([a,b]);return h;}
function run(g,steps,mode){
 const n=g.length;let A=Uint8Array.from(g),B=A.slice(),Z=A.slice(),wall=0,cold=0,wedge=0;
 if(g.some(x=>x>=64))throw Error("cache radix");
 for(let t=1;t<n;t++){let h=0;
  for(let i=0;i<n-t;i++){
   const x=A[i],y=A[i+1];
   let v=t===1&&mode>0?top(x,y,i>0&&mode===2):Math.max(x-(y&1),y-(x&1));
   if(steps>1&&t>=2&&v>1)v=Math.min(v,two(B[i],B[i+1],B[i+2]));
   Z[i]=v;h=Math.max(h,v);if(v>1){if(i===0&&!wall)wall=t;if(i<3*t)wedge++;}
  }
  [B,A,Z]=[A,Z,B];if(h<=1){cold=t;break;}
 }
 return {wall,cold,wedge};
}


const wanted=[
 [25000,24989,[[0,2471,1606174],[0,1347,323487],[0,1347,236833]]],
 [100000,99991,[[0,8675,16648656],[0,7769,11285370],[0,7496,10432655]]]
];
for(const [n,end,rows] of wanted){
 const [g,p]=sieve(n);if(p!==end)throw Error('last prime');
 for(let k=0;k<3;k++){
   const r=run(g,2,k);
   if(String([r.wall,r.cold,r.wedge])!==String(rows[k]))throw Error(JSON.stringify({n,k,r}));
 }
 if(run(g,1,0).wall!==8||run(g,1,1).wall!==57||run(g,1,2).wall!==57)throw Error('one-step');
}
const tape=[1,1,2,1,2,1,2,4];
function fold(a){return a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
const witnesses=[];
for(const a of [0,2])for(const b of [0,2])for(const c of [0,2])for(const d of [0,2,4]){
 const v=[1,1,a,1,b,1,c,d];let r=v;while(r.length>1)r=fold(r);
 if(r[0]>1)witnesses.push(v);
}
if(witnesses.length!==4||witnesses.some(v=>v[6]!==0||v[7]!==4)||run(tape,1,0).wall!==7||run(tape,1,1).wall!==0||run(tape,1,1).cold!==2)throw Error('synthetic alias');
console.log('positive-gap and mod-three seeding matched both prime prefixes and the synthetic alias');

```

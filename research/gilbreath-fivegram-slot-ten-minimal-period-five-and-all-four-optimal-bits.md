# Slot ten at sharp five-gram width: eventual period five, two exceptions

The [single-bit rule at width fifteen](https://github.com/eliottcassidy2000/math/blob/01b8212b0337ed9f339919da327ee126e497f509/research/gilbreath-fivegram-slot-ten-one-universal-bit.md) has period 15 away from one exception. Minimizing the period first gives a different optimum: **the least eventual period is 5, and at period 5 exactly two finite exceptions are necessary**. There are exactly four such optimum rules up to interchanging 0 and 1 (eight with named outputs). The lower bound already uses common-wheel pairs; the upper bound allows separate starts. The observation is still the first local non-one on prime-wheel-admissible tapes, not Gilbreath for consecutive primes.

An example returns 1 for residues 1, 2, 3 modulo 5, except at 2 return 0 and at 10 return 1. No calibration by record is needed.

## Common-wheel rays and minimum period

The replay gives a literal conflict between slot-ten values 4 and 10, and rays from each of five small values to arbitrarily large candidates:

| Small value | Initial large-side value | Both first failures |
|---:|---:|---|
| 2 | 47 | 6 and 5 |
| 4 | 51 | 6 and 5 |
| 8 | 59 | 9 and 7 |
| 10 | 69 | 9 and 7 |
| 16 | 45 | 6 and 5 |

Replace every occurrence of the second value in its pair by x congruent to that value modulo 31#, with x at least 10000. The word record stays equal because this same fresh letter substitution is made in both tapes. The values of both leading rows through the first failure are stable in the needed sense: before that row they are identically 1; at failure they are affine and never 1 on the ray. The replay checks this by carrying affine pairs and rejecting sign changes for x at least 10000 on each causal prefix. The common wheel is preserved through 31 by congruence of both offset sets to the literal examples, and larger primes cannot be covered by at most 32 sites. No prime-tuple conjecture is used.

If a proposed eventual period m is at most 4, the x-rays at 51 and 69 occupy intersecting classes modulo m, since gcd(31#,m) divides 18. The arbitrarily large coincident background residue must oppose both 4 and 10, contradicting the actual 4-versus-10 conflict. Thus the period must be at least 5.

## All two-exception bits at period five

Normalize the sensor's actual value at 10 to 1; the 4–10 edge fixes the value at 4 to 0. Write b_r for the eventual output at residue r, and c_x for the actual output at x. The five rays force

```
b2 = 1−c2;  b1 = 1−c4 = 1;  b4 = 1−c8 = 1−c10 = 0;
b0 = 1−c16.
```

Hence 2 must be an exception, and exactly one of 10 and 16 is an exception: 10 is exceptional if c16=1, 16 if c16=0. With no further exceptions, b3=c8=1. Thus c2 and c16 are the only two free bits. Equivalently, for each a,d in {0,1} the background vector on residues 0 through 4 is (1−d,1,1−a,1,0); set actual values at 2,10,16 to a,1,d, respectively; one of the latter two is not an exception. The [necessary 22-template residue table](https://github.com/eliottcassidy2000/math/blob/01b8212b0337ed9f339919da327ee126e497f509/research/gilbreath-fivegram-slot-ten-one-universal-bit.md) proves that all four rules really work: reducing that table modulo 5 keeps the five displayed ray constraints sufficient. This is a classification, not merely a sample of working bits.

The [four-gram eventual-period bound](https://github.com/eliottcassidy2000/math/blob/289251f3a3612cd258a28275d8a84f2f75dd7015/research/gilbreath-fourgram-gap-nine-sharp-eventual-period-fifteen.md) motivates the ray intersection. The atlas's [dyadic seam inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/dyadic-four-corner-periodic-inverse.md) suggested separating a recurring class from one marked integer; [mixed-wheel circular decoding](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/mixed-wheel-circular-window-decoding.md) contrasts different modular observations of the same candidate; [the apex-band conflict order](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/apex-band-conflict-order.md) distinguishes actual edges from coarsened bins. Neither the dyadic linear inverse nor a bin coloring was used as a substitute for the affine fold or the common-wheel witnesses.

## Exact replay

```js

function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p]));}
function ad(A,B,n,p,x0,joint=true){
 const x=Array(n).fill(-1), all=(1<<p)-1;for(let j=0;j<x0.length;j++){let t=A[j],z=x0[j]; if(x[t]!==-1&&x[t]!==z)return false; x[t]=z;}
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 if(x[i]>=0)return walk(i+1);for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}x[i]=-1;return false;}
 return walk(0);
}


function extend(a){let v=a.slice(),Last=[];for(let n=v.length;n;n--){Last.push(v[n-1]);for(let i=0;i+1<n;i++)v[i]=Math.abs(v[i]-v[i+1]);}let Q=[1];for(let x of Last.reverse())Q=[...new Set(Q.flatMap(z=>[x+z,...(x>=z?[x-z]:[])]))];return Q.filter(x=>x>0)}
function offsets(A){let b=[0];for(let x of A)b.push(b.at(-1)+2*x);return b;}
const pp=[2,3,5,7,11,13,17,19,23,29,31,37,41,43];
function admiss(A,B=[]){let q=[...new Set([...offsets(A),...offsets(B)])];return pp.every(p=>p>q.length||new Set(q.map(x=>x%p)).size<p);}
function depth(a){let n=a.length,v=a.slice();for(let d=0;n;n--,d++){if(v[0]!==1)return d;for(let i=0;i+1<n;i++)v[i]=Math.abs(v[i]-v[i+1]);}return a.length;}
function leading(k){let x=[[1]];for(let j=1;j<k;j++)x=x.flatMap(a=>extend(a).map(v=>[...a,v]).filter(a=>admiss(a)));return x;}
const pfx=leading(5);

function ray(w,x,d,X){let a=w.map(y=>y===x?[1,0]:[0,y]); for(let k=0;k<=d;k++){const [m,b]=a[0];if(k<d&&(m||b!==1)||k===d&&(m*X+b===1||(m*X+b-1)*m<0))return false;if(k===d)return true;
a=a.slice(1).map(([m,b],i)=>{m-=a[i][0];b-=a[i][1];let v=m*X+b;if(m*v<0)throw Error([m,b,v]);let sign=Math.sign(v)||Math.sign(m)||1;return [m*sign,b*sign];});}}const cases=[[[1,2,4,8,16,2,4,8,16,45,2,4,8,16,2],[1,2,4,8,16,45,2,4,8,16,2,4,8,16,2],[6,5],[16,45]],[[1,2,4,8,16,2,4,8,16,47,4,8,16,2,4],[1,2,4,8,16,47,4,8,16,2,4,8,16,2,4],[6,5],[2,47]],[[1,2,4,8,16,2,4,8,16,51,8,16,2,4,8],[1,2,4,8,16,51,8,16,2,4,8,16,2,4,8],[6,5],[4,51]],[[1,2,4,8,16,2,4,8,16,59,16,2,4,8,6],[1,2,4,8,16,59,16,2,4,8,16,2,4,8,6],[6,5],[8,59]],[[1,2,4,8,10,8,10,8,10,69,8,10,8,10,2],[1,2,4,8,10,8,10,69,8,10,8,10,8,10,2],[9,7],[10,69]],[[1,2,4,8,10,8,10,8,75,4,8,10,8,75,1],[1,2,4,8,10,8,75,4,8,10,8,10,8,75,1],[8,6],[4,10]]];
const rec=a=>[a.slice(0,5),a.slice(-5),a.slice(4).map((_,i)=>a.slice(i,i+5).join(",")).sort()].join("|");
for(const [a,b,f,[i,j]] of cases){
 if(rec(a)!==rec(b)||!admiss(a,b)||String([depth(a),depth(b)])!==String(f)||f[0]===f[1]||
 [a[9],b[9]].sort((x,y)=>x-y).join()!==[i,j].join())throw Error("fixture");
 if(j>16){
  if(!ray(a.slice(0,f[0]+1),j,f[0],10000)||!ray(b.slice(0,f[1]+1),j,f[1],10000))throw Error("ray");
 }
}
for(let a of [0,1])for(let d of [0,1]){
 const b=[1-d,1,1-a,1,0],bit=x=>x===2?a:x===10?1:x===16?d:b[x%5];
 for(const [k,y] of [[2,2],[4,6],[8,14],[10,9],[16,0]])if(bit(k)===bit(105+y))throw Error("class");
 if(bit(4)===bit(10))throw Error("edge");
}

```

## All period-15, one-exception rules

The same five rays also give the exact number on the other frontier point of [Hardy's tradeoff](https://github.com/eliottcassidy2000/math/blob/145ebe5363e76e7349b9a41b9d3cd716a328d69e/research/hardy-gilbreath-fivegram-eventual-period-exception-frontier.md): **512 rules up to flipping the bit, or 1024 with named outputs**. The only exception must be at 2. Normalize the output at 10 to 1. The fixed 4–10 edge and the rays force the background values b4=b9=0, b6=b10=1, b14=1−b8, and b0=1−b1. The actual read at 2 must be 1−b2. Therefore the nine free background residues are 1,2,3,5,7,8,11,12,13. All assignments work by the same necessary table. This counts actual readout functions, since the background is uniquely determined by the eventual tail.

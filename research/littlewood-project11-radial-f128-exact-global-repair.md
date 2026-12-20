# The exact global fixed-square radial repair cost over F128 is 7,525

Consider the pinned, squaring-invariant radial maps from F128² to F2² whose full fiber indicators have reduced degree at most 127. For the two named unit translations, allow any squaring-invariant point repair keeping the four pins, with no degree bound on that repair. Then the exact optimal edit count is **7,525 out of 16,384**, with **36 named palettes** attaining it. This certifies optimality of the earlier [7,525-edit witness](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b9462f989cb189bf92f37be322ea30a3e3db3cea/research/hardy-project11-radial-four-corner-mask-quotient.md); the previous [Walsh report-fiber optimization](https://github.com/eliottcassidy2000/math/blob/6d841d918ff11d8acfb26951d899855b1fac9fa1/research/project11-radial-k6-syndrome-and-f128-exact-report-fibre.md) was conditional on fixed separate-direction reports. Here all reports are allowed. This is finite and does not determine the limiting fraction as q grows.

## Encoding every admissible palette

There are 18 size-seven Frobenius orbits of nonbinary projective slopes. The four counts k_a of free orbits per color must all be odd, by the [radial indicator parity condition](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c94f3266bad3624b66e28d9b848357966aa683f0/research/heraclitus-project11-radial-pinned-translation-repair.md). Write the two Boolean color bits on those orbits as x,y. Then the condition is exactly: both have even weight and their dot product is one modulo two. Because the [four-corner tape is unchanged by a global free-color shift](https://github.com/eliottcassidy2000/math/blob/7f2d7fb51d78acb649aa3de9b8feade0ddcf67a7/research/littlewood-project11-radial-four-corner-kernel.md), set the last coordinate of each bit to zero. Relative to the first 16 coordinates, its penultimate coordinate is forced by even parity. Thus there are 2^16 gauges per bit. Each admissible pair has four corresponding named palettes; among these the smallest count k_a is the best one to shift to color zero, by the exact within-tape edit formula.

## Certifying the lower bound without enumerating 2^32 pairs

Write S=4096 for the number of binary squares, Z for the zero-XOR square count, and E for the sum of equal corrected-label pairs. The exact edit count is
```
D = 16384 − (3S+E−Z)/2.
```
This is the [four-corner identity](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c85a808dac90a9da347f627103c406872382b175/research/nemenyi-project11-radial-repair-averaged-aspect-ratio.md). Enumerating just the four odd counts summing to 18 gives E≤6096, attained by putting the unique count-3 color at zero in a permutation of (3,5,5,5). Therefore any palette tied with or improving on 7525 must satisfy Z≤666.

For each square form its GF(2) coefficient mask from the four orbit incidences plus the pinned color contribution. For a character chi of the two-bit output, applying it to the pinned contribution supplies a sign. Sum these signed rows by their 16-bit mask and take the Walsh transform. The three resulting tables F1,F2,F3 correspond to the three nontrivial output characters. For gauges a,b, character orthogonality gives
```
Z = (4096 + F1[a] + F2[b] + F3[a xor b])/4.
```
The minimum of F3 is −608, and a sorted F2 list gives an exact early stop for each a: if 4096+F1[a]+F2[b]−608>4·666, no later b can work. This leaves precisely **667,521** tested pairs, of which **144** actually have Z≤666. Exactly **36** of those pass the odd-count test. All 36 have Z=666 and satisfy E=6096 after a *unique* best free shift; hence all give D=7525, and there is no smaller answer. An original non-gauged optimum uses the indicated shift and so is counted exactly once. Direct evaluation of one winning palette on all 4096 squares gives the same number independently of the transform.

One winning label list on the smallest slope representatives in F2[t]/(t^7+t+1) is
```
representatives: 2, 3, 8, 9, 10, 11, 12, 13, 14, 15, 24, 25, 26, 27, 28, 29, 30, 31
labels:          2, 2, 3, 3, 0, 2, 0, 0, 1, 1, 2, 2, 1, 3, 1, 1, 3, 3
```
An odd Frobenius stabilizer cannot move a point inside one of the four-point cosets it fixes. Thus choosing a local majority repair and transporting it on square orbits realizes the cost with Frobenius imposed. The pinned coset has no edits.

## Replay
```js
const q=128,M=18,N=1<<(M-2),S=q*q/4;
function mul(a,b){let s=0;for(;b;b>>=1){if(b&1)s^=a;a<<=1;if(a&128)a^=131;}return s;}
const pow=(a,b)=>{let v=1;for(;b;b>>=1,a=mul(a,a))if(b&1)v=mul(v,a);return v};
const R=new Int8Array(q).fill(-1);R[0]=M+1;R[1]=M+3;const names=[];
for(let i=2;i<q;i++)if(R[i]<0){let z=i;const j=names.length;names.push(i);do{R[z]=j;z=mul(z,z);}while(z!==i);}
const inv=Array.from({length:q},(_,i)=>i?pow(i,q-2):0),F=Array.from({length:3},()=>new Int32Array(N));
const pop=x=>{x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
for(let x=0;x<q;x+=2)for(let y=0;y<q;y+=2){
 let r=0,c=0;for(let d=0;d<4;d++){const a=x^(d&1),b=y^(d>>1),j=a?R[mul(b,inv[a])]:b?M+2:M;if(j<M)r^=1<<j;else c^=j-M;}
 const z=(r&(N-1))^((r>>(M-2)&1)?N-1:0);
 for(let k=1;k<=3;k++)F[k-1][z]+=(pop(c&k)&1)?-1:1;
}
for(const f of F)for(let s=1;s<N;s*=2)for(let i=0;i<N;i+=2*s)for(let j=i;j<i+s;j++){let a=f[j],b=f[j+s];f[j]=a+b;f[j+s]=a-b;}

const Nmax=-1;let Emax=0;for(let a=1;a<=18;a+=2)for(let b=1;b<=18-a;b+=2)for(let c=1;c<=18-a-b;c+=2){const d=18-a-b-c;if(d<1||!(d&1))continue;const A=[a,b,c,d].map((k,i)=>7*k+(i>0?1:0));let e=3-3*A[0];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)e+=A[i]*A[j];Emax=Math.max(Emax,e);}
if(Emax!==6096)throw Error("pair cap");
const order=Array.from({length:N},(_,x)=>x).sort((a,b)=>F[1][a]-F[1][b]);
const min3=Math.min(...F[2]), base=q*q-(3*S+Emax)/2;
let best=7525, checked=0,legal=0,near=0,count=0, shiftCount=0,witness=[];
const lift=x=>x|((pop(x)&1)*N);
for(let a=0;a<N;a++){
 const x=lift(a),cx=pop(x);
 for(const b of order){let sum=F[0][a]+F[1][b];if((S+sum+min3)/4>2*(best-base))break;checked++;
  const z=(S+sum+F[2][a^b])/4;if(z>2*(best-base))continue;near++;
  const y=lift(b),c=pop(x&y);if(!(c&1))continue;legal++;
  const k=[M-cx-pop(y)+c,cx-c,pop(y)-c,c];if(k.some(v=>!(v&1)))throw Error("parity");
  const lo=Math.min(...k), votes=k.map(v=>7*v), V2=votes.reduce((s,x)=>s+x*x,0);
  const E=3+(q+1)**2/2-(V2+2*(q-2)+3)/2-2*7*lo;
  const d=q*q-(3*S+E-z)/2;
  if(d<best){best=d;count=0;shiftCount=0;witness=[];}
  if(d===best){count++;shiftCount+=k.filter(v=>v===lo).length;if(witness.length<6){const palette=names.map((_,j)=>(x>>j&1)^((y>>j&1)<<1)), shift=k.indexOf(lo);witness.push({a,b,shift,k,z,E,palette:palette.map(c=>c^shift)});}}
 }
}

if(best!==7525||checked!==667521||near!==144||legal!==36||count!==36||shiftCount!==36)
 throw Error("global census");
const pal=witness[0].palette;
function original(x,y){const j=x?R[mul(y,inv[x])]:y?M+2:M;return j<M?pal[j]:j-M;}
let direct=0;
for(let x=0;x<q;x+=2)for(let y=0;y<q;y+=2){
 const A=[0,0,0,0];for(let d=0;d<4;d++)A[original(x^(d&1),y^(d>>1))^d]++;
 direct+=4-Math.max(...A);
}
if(direct!==best)throw Error("direct replay");
console.log({best,Emax,checked,near,legal,count,shiftCount,direct,pal,names});
```

# The 0110 least-gap adjacency chart needs a height spread above 5.2615486309

The [two named forward probes](https://github.com/eliottcassidy2000/math/blob/745c2eb2edf52b8416e6ec30f5d2673749813bfc/research/collatz-0110-fifth-split-double-descent-to-depth-30.md) and the [adjacency reduction](https://github.com/eliottcassidy2000/math/blob/7b88f8442eead3545591de1bbe2d614730cb1bc5/research/collatz-0110-split-target-adjacency-one-residue.md) leave, for any cycle in this named chart,
```
m=25339+24576t,  p=45217+49152t=2m-5461,  t>=0,  t=0 (mod 8).
```
Keep both sites but read their **predecessors** instead of taking further forward steps. If both have thirteen odd predecessor steps inside the same interval beginning at $m$, their maximum height divided by $m$ is at least
```
44200649297 / 8400691963 = 5.261548630955...
```
The bound is sharp for the finite paired inverse test, even requiring every visited odd site to be prime to 3. It therefore excludes every hypothetical cycle of smaller height spread in this chart, independently of the forward census at deeper powers of 2. It is not a global cycle bound.

## The 144 / 1,440 resolution check

The [archived four-probe tournament Vandermonde](https://github.com/eliottcassidy2000/math/blob/5bcc7ebe62f460e4aa72673f31bf336915da6b26/04-computation/nine_and_ten.py) introduces 5 at determinant $1440=2^5\cdot3^2\cdot5$. The [archived 144 two-anchor determinant](https://github.com/eliottcassidy2000/numerology/blob/4d462bfef33cb815cd165a26d1de9cea83a98538/144/two-anchor-determinant-and-fibonacci-square.md) separates the dyadic 16 from the ternary 9. Both carriers suggest a sharp distinction here: 144 and 1440 both retain two ternary digits, but neither retains the next one.

In the simpler collar $[m,4m)$, three predecessor moves per probe leave exactly $t=16,24,40\pmod{72}$. Thus six residues mod 144 and sixty mod 1440 remain at this stage, with identical density. Four moves leave $t=16,96,112\pmod{216}$. For example $t=16$ and $t=1456$ are the same mod 1440 (and 144) but the first survives that fourth backward test and the second does not. Adding the factor 5 does not replace the third ternary digit. Five paired moves eliminate the whole collar. This is a statement about the arithmetic observations, not an identification with a tournament determinant or a claim about the first forward descent. The [separate 144/1440 forward test](https://github.com/eliottcassidy2000/math/blob/b8d1820be671bb7559add82073e37d346e3a3c9a/research/weil-collatz-144-1440-two-clock-shadow-and-depth-34.md) measures a different direction.

## Exact rational threshold

A positive odd site's potential predecessor is $(2^e y-1)/3$. Under the trial upper ratio $2^{23}/3^{13}<16/3$, only $e=1,2,3$ can contribute: already at $y=m\ge25339$, $e=4$ produces more than the trial cap. For each affine cylinder in $t$, split by the next ternary digit only if needed for integrality. Keep candidates in $[m,(2^{23}/3^{13})m)$ by clipping the affine inequalities; this can keep multiple branches. Apply this to both seeds at each depth.

At depth thirteen the only survivors under the trial cap are:

| First $t$ in its progression | Last predecessor from $m$ | Last predecessor from $p$ |
|---:|---:|---:|
| 341824 | 44200649297 | 22100317465 |
| 632248 | 81754743377 | 40877364505 |
| 825864 | 106790806097 | 53395395865 |

Each progression has step 4251528. For the first probe the final predecessor increases by 549755813888 per step, while $m$ increases by $24576\cdot4251528$. The ratio increases strictly in each progression (cross-multiplication checked in the replay), and the smallest initial ratio is the first row. Any path outside the trial cap is wider still. At the first row, the two inverse words `2212222121132` and `2113211211312` keep every listed site odd, prime to 3, and in $[8400691963,44200649297]$. This proves sharpness for the finite test without claiming that the paths are part of one true cycle.

## Exact replay
```js
function calc(K,C=4,Bot=1){
const m0=25339n,m1=24576n, p0=45217n,p1=49152n, cap=BigInt(C),bot=BigInt(Bot);
const fl=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y), cl=(x,y)=>-fl(-x,y);
const mod=(x)=>Number((x%3n+3n)%3n);
function clip(L,U,a,b){ // L<=s<=U and a+b*s>=0
 if(b===0n)return a>=0n?[L,U]:null;
 if(b>0n){const t=cl(-a,b);if(t>L)L=t;}
 else{const t=fl(a,-b);if(U===null||t<U)U=t;}
 return U!==null&&L>U?null:[L,U];
}
let A=[[0n,8n,0n,null,m0,8n*m1,p0,8n*p1]];
const stats=[];
function pass(A,k){
 let B=[];
 for(const [t,D,L,U,y,a,z,b] of A){
  for(let r=0n,delta=(a%3n?3n:1n);r<delta;r++){
   let t1=t+D*r,D1=D*delta, yy=y+a*r,aa=a*delta,zz=z+b*r,bb=b*delta,lo=cl(L-r,delta),hi=U===null?null:fl(U-r,delta);
   if(hi!==null&&lo>hi||mod(yy)===0)continue;
   let M0=m0+m1*t1,M1=m1*D1;
   for(let e=1;e<=3;e++){
    const q=1n<<BigInt(e),u0=q*yy-1n,u1=q*aa;if(u0%3n)continue;
    const x=u0/3n,ax=u1/3n;
    let Q=clip(lo,hi,x-M0,ax-M1);
    if(Q)Q=clip(...Q,cap*M0-1n-bot*x,cap*M1-bot*ax);
    if(Q)B.push([t1,D1,...Q,zz,bb,x,ax]);
   }
  }
 }
 return B;
}
for(let j=1;j<=2*K;j++){
 A=pass(A,j);
 if(j%2===0){
  let den=A.reduce((best,x)=>x[1]>best?x[1]:best,8n);
  let count=A.reduce((s,x)=>s+(x[3]===null?den/x[1]:0n),0n);
  stats.push([j/2,A.length,String(den),String(count),A.filter(x=>x[3]!==null).length]);
 }
 if(A.length>2e5||!A.length)break;
}
return {stats,A};}

const narrow=calc(5,4,1).stats;
if(String(narrow.map(row=>row[1]))!=="1,2,3,3,0")throw Error("narrow");
const r=calc(13,8388608,1594323);
const want=[
 [341824n,44200649297n,549755813888n,22100317465n,274877906944n],
 [632248n,81754743377n,549755813888n,40877364505n,274877906944n],
 [825864n,106790806097n,549755813888n,53395395865n,274877906944n]
];
const got=r.A.sort((x,y)=>x[0]<y[0]?-1:1);
const m=t=>25339n+24576n*t;
for(let i=0;i<want.length;i++){
 const [t,D,L,U,y,a,z,b]=got[i];
 if(D!==4251528n||L!==0n||U!==null||String([t,y,a,z,b])!==String(want[i]))throw Error("census");
 if(a*m(t)<=y*24576n*D||y*m(want[0][0])<want[0][1]*m(t))throw Error("ratio");
}
if(got.length!==3)throw Error("length");
const t=341824n,M=m(t),limit=44200649297n;
for(const [start,word] of [[M,"2212222121132"],[45217n+49152n*t,"2113211211312"]]){
 let y=start;
 for(const e of word){
   const n=(1n<<BigInt(e))*y-1n;if(n%3n)throw Error("noninteger");y=n/3n;
   if(y<M||y>limit||!(y%2n)||!(y%3n))throw Error("bad witness");
 }
}

```

## Joint cutoff with forward descent

On the stated minimum-cutoff input of the [depth-35 forward search](https://github.com/eliottcassidy2000/math/blob/dfb2c5675c22359eb3c97c62c80ef26c75727bfa/research/fermat-collatz-fifth-split-depth35-and-all-band-11349-merge-fence.md), there are 26,369,664 unresolved forward cylinders modulo $2^{35}$, all $t=0\pmod8$. The paired inverse test below the trial cap leaves three cylinders modulo $8\cdot3^{12}$. By CRT, the two certificates together leave at most **79,108,992 out of 18,260,173,718,028,288 classes**, fewer than $4.333\times10^{-9}$ as a fraction. This is an exact class count for the combined finite screens, not a probabilistic independence assumption, and the survivors are not cycle witnesses.

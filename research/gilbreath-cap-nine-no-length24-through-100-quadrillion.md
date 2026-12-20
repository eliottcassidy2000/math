# The cap-nine ceiling of 23 extends through 10^17

For starts above 41 and at most 10^17, no run has 24 positive cells in the cap-nine depth-three, fixed-residue problem. The [previous exact result](https://github.com/eliottcassidy2000/math/blob/be3ad34b4f667692977cb66ee007a0e0e83aec4f/research/euler-gilbreath-cap-nine-length24-mask-sieve-through-ten-quadrillion.md) covers 42 through 10^16. This scan covers the disjoint interval (10^16,10^17] using the same complete 40 marked words and no check of unselected holes. It excludes length 24; it does not assert that length 23 occurs.

After the wheel through 41 and the two stripe primes 43 and 47, exactly **966,481,787 marked starts** remain in the new interval. All have a selected-site divisor at most **2423**. Exactly 27 marks pass the old cutoff 1291. The new sharp cutoff witness is the word `732184878487626781518151873` at phase 181 and start **10105390957785947**: its selected site 10105390957786013 is divisible by 2423 and no selected site is divisible by a smaller prime. Every tested selected site is larger than the tested primes.

| Group | Phases through 41 | Marks after 43 and 47 | Pass 1291 | Largest least blocker |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1200724 | 310767813 | 6 | 1667 |
| 1 | 798966 | 111760586 | 6 | 2423 |
| 2 | 250104 | 30358220 | 0 | 953 |
| 3 | 250104 | 30355892 | 3 | 1759 |
| 4 | 798966 | 111761552 | 7 | 2027 |
| 5 | 250104 | 30356171 | 1 | 1303 |
| 6 | 1200724 | 310764477 | 4 | 1373 |
| 7 | 250104 | 30357076 | 0 | 811 |

## Why the stripe replay is exact

Keep the [eight overlap groups](https://github.com/eliottcassidy2000/math/blob/a54ecc8f3c47a83d8f457136f0bb0b0e83aec4f/research/shannon-gilbreath-length24-shared-selected-site-mask-sieve.md), with start N+2310k for each representative. Every surviving phase through 41 writes k=a+jW, W=131710070791, 0≤a<W. Rather than regenerate the forbidden word masks at 43 and 47 for each (a,j), precompute one stripe for each a mod (43·47). Its addresses are j and its values are precisely the word-mask intersection for those two primes. Intersect with the actual mask of the wheel phase a, then continue testing primes in order, retaining the actual word bits. This uses the [exact phase-union law](https://github.com/eliottcassidy2000/math/blob/1a306e444de0c8f83bcb787d0a0ab855583fcf6c/research/gilbreath-length24-wheel-compression-exact-phase-law.md), not independence of words in the same stripe.

Compute each word's endpoints for k with integer division in BigInt *before* scanning. In this scan k≤10^17/2310<2^53, so the progression indices and residue lookups are exact in Number arithmetic. Within a group the endpoint k-values of different words differ by at most one because the representatives lie within one 2310 interval; consequently only the first and last j for an actual phase can need individual word bounds. Full physical starts and the sharp-cutoff witness are reconstructed in BigInt.

## Exact replay

Precede this code with the `rows` literal from the linked previous standalone scan (40 entries in its original order). The code reconstructs every group from the selected masks. All the arithmetic above the exact index bound is confined to BigInt.

```js
function scan(rows,lo,hi,top,onGroup){
const primes=[];for(let p=13;p<=top;p+=2){let yes=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){yes=false;break;}if(yes)primes.push(p);}
const wheel=primes.filter(p=>p<=41), block=primes.filter(p=>p>=53), join=[43,47], J=43*47;
const masks=rows.map(([w,s])=>{let N=2*s%1155;if(!(N%2))N+=1155;let o=[N];for(let g of w)o.push(o.at(-1)+2*+g);return o;});
const todo=new Set(masks.map((_,i)=>i)),groups=[];while(todo.size){let S=[[...todo][0]];todo.delete(S[0]);for(let i of S)for(let j of [...todo])if(masks[i].filter(o=>masks[j].includes(o)).length>=26){S.push(j);todo.delete(j);}groups.push(S);}
const out=[];
for(const [gi,S] of groups.entries()){
let all=(1<<S.length)-1,sites=[...new Set(S.flatMap(i=>masks[i]))], W=1, A=[0],F=[all];
function table(p){let t=new Uint16Array(p),inv=1;while((2310*inv)%p!==1)inv++;for(let x of sites){let bits=0;S.forEach((i,j)=>{if(masks[i].includes(x))bits|=1<<j;});t[((p-x%p)*inv)%p]|=bits;}return t;}
for(const p of wheel){const Z=table(p),B=[],C=[];for(let i=0;i<A.length;i++)for(let d=0,a=A[i];d<p;d++,a+=W){const v=F[i]&~Z[a%p];if(v){B.push(a);C.push(v);}}A=B;F=C;W*=p;}
const hiK=S.map(i=>Number((hi-BigInt(masks[i][0]))/2310n));
const loK=S.map(i=>Number((lo-BigInt(masks[i][0])+2309n)/2310n));
const hi0=Math.max(...hiK),lo0=Math.min(...loK), jmax=Math.floor(hi0/W),jmin=Math.max(0,Math.floor(lo0/W));
const Z43=table(43),Z47=table(47),via=Array(J);
for(let r=0;r<J;r++){let a=r%43,b=r%47,aa=W%43,ab=W%47;
  let t=[];for(let j=jmin;j<=jmax;j++){let v=all&~Z43[(a+j*aa)%43]&~Z47[(b+j*ab)%47];if(v)t.push(j,v);}
  via[r]=Int32Array.from(t);
}
const tab=block.map(table), shift=block.map(p=>Int32Array.from({length:jmax+1},(_,j)=>j*(W%p)%p)),sh=block.map(p=>W%p),phase=new Int32Array(block.length),valid=new Int8Array(block.length);
let max=0,above=0,afterTwo=0,wit=[],live=[];
function pop(x){let c=0;while(x){x&=x-1;c++;}return c;}
for(let i=0;i<A.length;i++){
 const a=A[i], mask=F[i], data=via[a%J];valid.fill(0);
 const low=Math.ceil((lo0-a)/W), high=Math.floor((hi0-a)/W);
 for(let z=0;z<data.length;z+=2){const j=data[z];if(j<low)continue;if(j>high)break;
  let v=mask&data[z+1];if(!v)continue;
  const k=a+j*W;if(j===low||j===high)for(let b=0;b<S.length;b++)if(k<loK[b]||k>hiK[b])v&=~(1<<b);
  if(!v)continue;afterTwo+=pop(v);
  for(let b=0;b<block.length&&v;b++){const p=block[b];if(!valid[b]){valid[b]=1;phase[b]=a%p;}let r=phase[b]+shift[b][j];if(r>=p)r-=p;
   const hit=v&tab[b][r];if(hit){if(p>1291)above+=pop(hit);if(p>max){max=p;const e=31-Math.clz32(hit);wit=[String(2310n*BigInt(k)+BigInt(masks[S[e]][0])),rows[S[e]]];}v^=hit;}}
  if(v)for(let b=0;b<S.length;b++)if(v&(1<<b))live.push([String(2310n*BigInt(k)+BigInt(masks[S[b]][0])),rows[S[b]]]);
 }
}
const r={gi,size:S.length,classes:A.length,W,jmin,jmax,afterTwo,max,above,wit,live};out.push(r);onGroup(r);
}
return out;
}
const r=scan(rows,10000000000000001n,100000000000000000n,4099,()=>{});
const got=r.map(z=>[z.gi,z.afterTwo,z.max,z.above,z.live.length]);
const want=[[0,310767813,1667,6,0],[1,111760586,2423,6,0],
 [2,30358220,953,0,0],[3,30355892,1759,3,0],[4,111761552,2027,7,0],
 [5,30356171,1303,1,0],[6,310764477,1373,4,0],[7,30357076,811,0,0]];
if(JSON.stringify(got)!==JSON.stringify(want))throw Error("stripe scan");
if(r[1].wit[0]!=="10105390957785947")throw Error("sharp cutoff witness");
```

This is a finite selected-site exclusion. It neither proves any asymptotic prime bound nor shows that the stated ceiling is hit.

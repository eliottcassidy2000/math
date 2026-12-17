# Sharp three-phase diameter 81 at depth ten, and a prime-input witness at eleven

In the [exact scalar-mark model](https://github.com/eliottcassidy2000/math/blob/5604b62ea8bfa2bb17997e9293db0ebf4cb46dee/research/gilbreath-three-phase-exact-mark-diameter-and-realizable-stencils.md), the universal depth-ten minimum diameter for the three marks (0,U,M) is **81**, attained exactly at U=16,20,61,65. Requiring a unit gap raises it to **87**. Universal here means all increasing odd base tapes; exactness uses the prior backward realization of every frozen lower-row sign pattern. No claim is made that actual consecutive primes realize every pattern.

## A two-stage compression with the orientation restored

Keep the physical stencil through width eight. At the next sign choice apply one transpose difference. After this operation width is nine and there is just one free sign choice left. Partition those nine coefficients into three absolute-value multisets, three entries each. These are enough: the last signs are independent, so each phase attains exactly the signed sums of its own multiset, independently of the others. The last two differences, after grouping, send sums (a,b,c) to (a+b−2c,b+c−2a,c+a−2b). Equivalently this output, up to cyclic order, is obtained by subtracting 3a,3b,3c from the common sum a+b+c.

Sorting the three multisets and sorting the output triples is legitimate **only if the final ratio test checks both orientations**. For every physical sign pattern, reversing its dependency window reverses its stencil up to a common sign (transpose difference anticommutes with reversal and the free diagonal signs are merely permuted). Together with cyclic shifts of the starting phase, this gives every permutation of the three grouped positions in the universal test. Thus record both ratios from each opposite-sign coefficient pair. The all-ratio closure in the replay is important: keeping just oriented adjacent pairs after sorting spuriously accepts diameter 79.

There are 141,816 physical states at width eight. The next step compresses to 1,337,520 multiset signatures. The replay records 9,969 sorted output triples modulo permutation among its sign representatives and 16,439 forbidden reduced ratios cumulatively through depth ten. Testing positive sorted integer marks in increasing diameter gives the stated minima. Coefficients fit in the index range because their sum is zero and their absolute sum is at most 2^10.

## Concrete gap between the progression clock and actual prime inputs

The [arithmetic-progression clock](https://github.com/eliottcassidy2000/math/blob/2f03cefacb35d3c1c29ee45b0b9c745b44eabdf6/research/gilbreath-three-phase-arithmetic-progression-euclid-clock.md) first vanishes at depth **52** for (0,16,81), since the relevant Euclidean quotient sum of (48,49) is 49. But this universally optimal depth-ten mark can already fail at depth **11**. One integer base realizing the tie is
```
1,3,541,1655,2439,2895,3885,5775,7239,9563,11457,13349.
```
In rotation (16,81,0), the responsible grouped row is (243,−48,−195), with 243·16−48·81=0. The base absolute-difference triangle has its first zero on the last row; the lower-row comparisons are strict, so sufficiently large dilations retain their signs.

This specific obstruction also has a base on **actual prime inputs**, namely
```
487997, 492617, 1735397, 4308737, 6119777, 7173137, 9460037, 13825937, 17207777, 22576217, 26951357, 31321877.
```
These are the integer base positions scaled by 2310 and translated, so their signed comparisons agree with the integer witness. Exact trial division verifies all twelve as prime. The explicit perturbation P_i↦10,500,000,001·P_i+210·m_i with m=(16,81,0) repeated has no zero through depth ten and a zero at depth eleven. The base primes are not consecutive (488003 already lies between the first two), and the perturbed values are not claimed to be prime. This only separates the progression clock from the universal test even on prime inputs, not from the leading Proth–Gilbreath boundary.

## Replay

For the fixed last-sign step, each sorted coefficient group is stored by its three absolute values; the recorded ratio set is closed under reciprocation after the sorted traversal. The width-nine check repeats the pinned depth-nine census before optimizing depth ten.

```js
function exactTen(){
 const diff=w=>[-w[0],...w.slice(1).map((x,i)=>w[i]-x),w.at(-1)];
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const forbidden=new Set();
 const record=(c)=>{for(let j=0;j<3;j++){const b=c[j],d=c[(j+1)%3];if(b*d<0){const s=gcd(Math.abs(b),Math.abs(d));forbidden.add(Math.abs(b)/s+'/'+Math.abs(d)/s);}}};
 let state=[[-1,1]];
 for(let n=2;n<=8;n++){
  for(const w of state){const c=[0,0,0];diff(w).forEach((v,j)=>c[j%3]+=v);record(c);}
  if(n===8)break;
  const next=new Map();
  for(const w of state)for(let k=0;k<2**(n-1);k++){let v=diff(w.map((x,j)=>j&&((k>>(j-1))&1)?-x:x));if(v[0]<0)v=v.map(x=>-x);next.set(v.join(','),v);}
  state=[...next.values()];
 }
 const seen9=new Set();
 for(const w of state){const C=[[w[0]],[0],[0]];
  for(let j=1;j<8;j++)C[j%3]=C[j%3].flatMap(x=>[x+w[j],x-w[j]]);
  for(const a of C[0])for(const b of C[1])for(const c of C[2]){const x=a+b-2*c,y=b+c-2*a,z=c+a-2*b,key=x+','+y;if(!seen9.has(key)){seen9.add(key);record([x,y,z]);}}
 }
 if(forbidden.size!==4223)throw Error(forbidden.size);
 const ids=new Int32Array(1<<21);const sums=[null],unique=new Set();
 const grp=(a,b,c)=>{a=Math.abs(a);b=Math.abs(b);c=Math.abs(c);if(a>b){let z=a;a=b;b=z;}if(b>c){let z=b;b=c;c=z;}if(a>b){let z=a;a=b;b=z;}
  let k=a*16384+b*128+c,v=ids[k];if(v)return v;const s=[...new Set([a+b+c,a+b-c,a-b+c,a-b-c,-a+b+c,-a+b-c,-a-b+c,-a-b-c])].sort((x,y)=>x-y);
  ids[k]=sums.length;sums.push(s);return ids[k];};
 const square=new Uint8Array(1025*1025),base=1<<17;let projected=0,processed=0;
 for(const w of state){
  for(let k=0;k<128;k++){
   const a=w[0],b=k&1?-w[1]:w[1],c=k&2?-w[2]:w[2],d=k&4?-w[3]:w[3],e=k&8?-w[4]:w[4],f=k&16?-w[5]:w[5],g=k&32?-w[6]:w[6],h=k&64?-w[7]:w[7];
   let A=grp(a,d-c,g-f),B=grp(b-a,e-d,h-g),C=grp(c-b,f-e,h);
   if(A>B){let z=A;A=B;B=z;}if(B>C){let z=B;B=C;C=z;}if(A>B){let z=A;A=B;B=z;}
   if(C>=base)throw Error("base");
   const key=(A*base+B)*base+C;if(unique.has(key))continue;unique.add(key);
   const aa=sums[A],bb=sums[B],cc=sums[C];
   for(const a of aa)if(a>=0)for(const b of bb)for(const c of cc){
    const x=a+b-2*c,y=b+c-2*a,z=c+a-2*b;
    const lo=Math.min(x,y,z),hi=Math.max(x,y,z);
    if(lo < -512||hi>512)throw Error("bound");
    const q=(lo+512)*1025+hi+512;
    if(!square[q]){square[q]=1;projected++;record([lo,-lo-hi,hi]);}
   }
  }
 }
 for (const f of [...forbidden]) {const [u,v]=f.split('/');forbidden.add(v+'/'+u);}
 let M=1,a=[];while(!a.length){M++;for(let A=1;A<M;A++){const q=gcd(A,M);if(!forbidden.has(M/q+'/'+A/q))a.push(A);}}
 let unit=2;while(forbidden.has(unit+'/1'))unit++;
 return {M,a,unit,groupedModuloPermutation:projected,groupSignatures:unique.size,forbidden:forbidden.size};
}
console.log(exactTen());
const P=[487997,492617,1735397,4308737,6119777,7173137,9460037,13825937,17207777,22576217,26951357,31321877];
for(const n of P) {
  if(n<3 || n%2===0)throw Error("not odd prime");
  for(let p=3;p*p<=n;p+=2)if(n%p===0)throw Error("composite");
}
let a=P.map((n,i)=>10500000001n*BigInt(n)+210n*BigInt([16,81,0][i%3]));
for(let r=1;a.length>1;r++){
 a=a.slice(1).map((n,i)=>n>a[i]?n-a[i]:a[i]-n);
 if(a.some(n=>!n)!==(r===11))throw Error("wrong first zero");
}
```

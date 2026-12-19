# Sharp cross-prime avoidance windows at 31, 37 and 67

**FINITE-EXACT** for the actual three uniform-return clocks II, IP, PP. This is simultaneous local nondivisibility at three selected moduli, not a prime-attainment result.

Use the [same normalized seed rows and short periods](chan-pak-uniform-return-asymmetric-37-67-square-exclusion.md). A phase is good if all three clocks are nonzero at **each** of the selected prime-power precisions, a total of nine reads. For precisions (e31,e37,e67) in {1,2}³, the minimum length such that **every consecutive window** contains a good phase is:

| (e31,e37,e67) | Sharp length | Bad starts at one slot shorter, per common period |
| --- | ---: | ---: |
| (1,1,1) | 11 | 2 |
| (2,1,1) | 9 | 3 |
| (1,2,1) | 9 | 14 |
| (2,2,1) | 6 | 48 |
| (1,1,2) | 8 | 4 |
| (2,1,2) | 6 | 3 |
| (1,2,2) | 6 | 63 |
| (2,2,2) | 4 | 64 |

In particular, ten straight bad phases can occur at first precision, beginning at r=16,782,199 modulo 33,686,863 (return length s=r+2). At all three squares there is a three-bad run at r=345,321,155 modulo 1,246,413,931. Its three offending reads are successively PP at 67², IP at 31², and IP at 37². The four-slot upper bound also holds when all three exponents are raised further, by reduction.

## Interval CRT instead of scanning the combined period

At each prime, compute one local period of the union of zeros of the three clocks. For a candidate window length L write a local start as an L-bit mask of slots where at least one clock vanishes at that modulus. A global window is bad iff the OR of its three masks is all ones.

The periods at 31 and 37 are coprime at all precisions here. A fixed local start z at 67 therefore imposes two independent restrictions: the start at 31 must be z modulo gcd(T31,T67), and the start at 37 must be z modulo gcd(T37,T67). In these two buckets, multiply the multiplicities of local masks for every pair whose union with the 67-mask covers all slots. The CRT gives exactly one global start residue for each compatible tuple, so summing over z counts every bad start once. The calculation keeps the time masks, not just the numbers of zeros or pairwise intersections. It never walks the billion-phase joint period.

The replay is in Node. State returns at the displayed prime-square periods are checked directly; a period suffices for the exhaustive CRT argument even without relying on minimality.

```js
const seed=[[81281,95481,190337],[82467,97335,193995],[83673,99225,197721]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
function screen(p,m){
 const q=p*p,V=seed.map(row=>row.map(x=>x%q)), saved=JSON.stringify(V);
 const A=[[],[],[],[]],B=[[],[],[],[]];
 for(let i=0;i<m*p;i++){
  let a=false,b=false;
  for(let j=0;j<3;j++){
   if(i<m&&V[j][0]%p===0){A[j].push(i);a=true;}
   if(!V[j][0]){B[j].push(i);b=true;}
   const [x,y,z]=V[j];V[j]=[y,z,(x+y+z)%q];
  }
  if(a)A[3].push(i);if(b)B[3].push(i);
 }
 if(JSON.stringify(V)!==saved)throw Error("period");
 return [{T:m,lists:A},{T:m*p,lists:B}];
}
const S=[screen(31,331),screen(37,469),screen(67,1519)];
function coverWindows(A,B,C,L){
 const t0=A.T,t1=B.T,t2=C.T,g0=gcd(t0,t2),g1=gcd(t1,t2),f=(1<<L)-1;
 const masks=({T,lists})=>{
  const Z=new Uint8Array(T);for(let i of lists[3])Z[i]=1;
  const m=new Int32Array(T);for(let i=0;i<T;i++)for(let j=0;j<L;j++)m[i]|=Z[(i+j)%T]<<j;return m;
 };
 const a=masks(A),b=masks(B),c=masks(C);
 const bank=(m,g)=>{
  const D=Array.from({length:g},()=>new Map());
  for(let i=0;i<m.length;i++){const R=D[i%g];let y=R.get(m[i]);if(y)y[0]++;else R.set(m[i],[1,i]);}
  return D;
 };
 const X=bank(a,g0),Y=bank(b,g1);let H=0,first=null;
 const Q=new Map();
 for(let z=0;z<t2;z++){
  const x=z%g0,y=z%g1,k=x+g0*(y+g1*c[z]);
  let R=Q.get(k);
  if(!R){R=[0,null];for(const [u,[nu,ix]] of X[x])for(const [v,[nv,iy]] of Y[y])if((u|v|c[z])===f){R[0]+=nu*nv;R[1]??=[ix,iy];}Q.set(k,R);}
  H+=R[0];if(R[1]&&!first)first=[...R[1],z];
 }
 return [H,first];
}

const lengths=[11,9,9,6,8,6,6,4], previous=[2,3,14,48,4,3,63,64];
for(let w=0;w<8;w++){
 const T=S.map((D,i)=>D[w>>i&1]); const L=lengths[w];
 if(coverWindows(...T,L)[0]||coverWindows(...T,L-1)[0]!==previous[w])throw Error(w);
}
for(const [w,r,L] of [[0,16782199,10],[7,345321155,3]]){
 const T=S.map((D,i)=>D[w>>i&1]);
 for(let j=0;j<L;j++)if(!T.some(U=>U.lists[3].includes((r+j)%U.T)))throw Error("witness");
}
```

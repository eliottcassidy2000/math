# One Pascal transform shares neighboring rail reads without merging their gcds

[Cauchy's actual-half-gap gate screen](https://github.com/eliottcassidy2000/math/blob/64afcf6de6e1a911e3587974b8648ec77745e35b/research/gilbreath_penultimate_rail_gcd_pascal_prime_half_gap_screen.md) computes each parent's own gcd and the folded height's parity in those local units. These gcds must stay separate. For every depth on **two adjacent right endpoints**, one word-valued subset transform supplies both sets of parities, even though the normalization can change at every depth. No wall assumption is used in this read; the separate [pinned-band Gray mark](https://github.com/eliottcassidy2000/math/blob/57878088d13bbc19817a7dbf74f716d3832293b5/research/gilbreath_penultimate_rail_single_gray_mark_and_short_cooling_20261215.md) concerns the numerical branch history, not this parity read.

For a nonnegative raw tape a_i, end E, and depth h, put
```
g_E(h) = gcd(a_(E−h),…,a_E),
X_E(h) = XOR of the integer words a_(E−s) over all binary submasks s of h.
```
If g=0 the folded cell is zero. Otherwise divide the input window by g and take absolute differences. This gives the original height divided by g. Modulo two, absolute difference is XOR, and Lucas gives exactly the indicated submask sum. Write g=2^v·u with u odd. The parity of a_i/g equals bit v of a_i (all the entries are divisible by 2^v, and division by the odd u does not change parity). Taking that bit commutes with XOR. Therefore **the parity in each window's own gcd units is bit v₂(g_E(h)) of X_E(h)**. No claim is made that other bits of the actual folded height are given by this word.

For depths 0,…,H, compute X_E once by a standard Boolean subset-zeta XOR on the reversed input a_E,a_(E−1),…,a_(E−H), padded to the next power of two. No normalization is needed at this stage. Pascal's rule then gives the exact *word* identity
```
X_(E+1)(0) = a_(E+1),
X_(E+1)(h+1) = X_(E+1)(h) XOR X_E(h).
```
This follows by splitting the binary Pascal coefficients of row h+1 into the two shifted copies of row h; it is an identity of XOR-linear operations, not a fold identity for full numerical heights. Recover the neighboring entire sequence in one cumulative pass. Run two separate suffix-gcd scans (and range scans, if wanted) and select the bit independently in each. Total work for both rays is O(H log(H+2)) word-XORs and O(H) gcd/range updates, using O(H) words. The method can start on any already computed shallow row. For only a few gates, direct submask reads may still be cheaper.

For a positive depth the original raw range bounds the actual folded height; round that bound down to the required parity in units of the local gcd. The smallest possible height is zero or g, according to that same parity. This supplies Cauchy's separate upper and lower bounds for every adjacent parent pair in the two rays. It neither merges the gcds nor decides a gate when the two intervals still overlap. At depth zero use the actual entry. When every window is binary after normalization the parity gives its complete height; in general it does not.

The replay compares the two shared rays with literal folded integer triangles: 269,868 individual cells in blocks of actual odd-prime half-gaps and 192,000 individual cells in scaled synthetic blocks, including zero suffixes. The true prime-2 wall is never used.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const ctz=x=>{let t=0;while(x&&x%2===0){x/=2;t++;}return t;};
function prepare(a,E,H){
 let P=1;while(P<=H)P*=2;
 const z=new Int32Array(P);
 for(let j=0;j<=H;j++)z[j]=a[E-j];
 for(let bit=1;bit<P;bit*=2)for(let j=0;j<P;j++)if(j&bit)z[j]^=z[j^bit];
 const w=new Int32Array(H+1);w[0]=a[E+1];
 for(let h=0;h<H;h++)w[h+1]=w[h]^z[h];
 const g0=[],g1=[],ranges=[];
 let g=0,gp=0,lo0=Infinity,hi0=0,lo1=Infinity,hi1=0;
 for(let h=0;h<=H;h++){
  const x=a[E-h],y=a[E+1-h];
  g0.push(g=gcd(g,x));g1.push(gp=gcd(gp,y));
  lo0=Math.min(lo0,x);hi0=Math.max(hi0,x);lo1=Math.min(lo1,y);hi1=Math.max(hi1,y);
  ranges.push([h?hi0-lo0:hi0,h?hi1-lo1:hi1]);
 }
 return {z,w,g0,g1,ranges};
}
function check(a,E,H){
 const R=prepare(a,E,H),b=a.slice(E-H,E+2);let c=0;
 for(let h=0;h<=H;h++){
  for(const [s,z,g] of [[0,R.z,R.g0],[1,R.w,R.g1]]){
   const x=b[b.length-2+s], d=g[h];
   if(d===0){if(x!==0)throw Error("zero");}
   else{
    const parity=(z[h]>>>ctz(d))&1;
    if(x%d||(x/d)%2!==parity)throw Error("normalized parity");
    const top=R.ranges[h][s],U=d*(parity+2*Math.floor((top/d-parity)/2));
    if(x<d*parity||x>U)throw Error("range");
   }
   c++;
  }
  for(let i=0;i<b.length-1;i++)b[i]=Math.abs(b[i+1]-b[i]);b.pop();
 }
 return c;
}
const S=new Uint8Array(350000),P=[];
for(let p=2;p<S.length;p++)if(!S[p]){P.push(p);for(let i=p*p;i<S.length;i+=p)S[i]=1}
const g=P.slice(2,20002).map((p,i)=>(p-P[i+1])/2);
let pChecks=0,rChecks=0,seed=381112;
for(let i=130;i<g.length-1;i+=19)pChecks+=check(g,i,128);
const rand=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let i=0;i<1000;i++){
 const scale=1<<((rand()>>>16)%12);
 const x=Array.from({length:98},()=>((rand()>>>10)%17)*scale);
 if(i%11===0)x.fill(0,20,98);
 rChecks+=check(x,96,95);
}
console.log({pChecks,rChecks});
```

# The missing mod-4 read for the gap-18 height-six phase board

The [flat-ancestor theorem](https://github.com/eliottcassidy2000/math/commit/b473ae9832547321d18353eebd3d9e0d69a6c986) turns a late candidate height six into a four-row linear phase sieve. The linear phase does not determine its apex. Here is exactly which nonlinear input it needs: **for an opposing-parity pair, read whether the odd entry is smaller.** Only those comparisons selected by the final Pascal cone enter the apex. Equal-parity comparisons and all comparisons at or after the forced flat layer contribute nothing.

## One local carry

Let a(t,i) be the unsigned half-gap triangle of a given word. Put v(t,i)=a(t,i) mod 2 and b(t,i)=floor(a(t,i)/2) mod 2. All equations below use F_2; write Delta=1+S with S the right shift. For the two inputs x,y at a cell, let c be zero when their parities agree and otherwise one exactly when the odd input is the smaller.

    v_(t+1) = Delta v_t
    b_(t+1) = Delta b_t + c_t.

Indeed abs(x-y)=x+y-2 min(x,y). Its second bit is b(x)+b(y)+(x mod 2)(y mod 2)+(min(x,y) mod 2). If the input parities agree, the last two terms cancel. If not, their sum is precisely the marked comparison. Thus the nonlinear read is a directed comparison on the induced mixed-parity edges, not a function of the two low raw bits.

In particular the half-gap words (1,2,1) and (1,2,9) have the same raw residues mod 4 and both obey the small marked residue tests: their cumulative half-offsets are (0,1,3,4) and (0,1,3,12), respectively. Their final unsigned apices are 0 and 6. This example is not a prime-tuple occurrence.

Iterating the identity gives the exact apex formula

    b(T,0) = XOR_{i subset T} b(0,i)
             + XOR_{0 <= t < T} XOR_{i subset (T-1-t)} c(t,i),

where subset means bit-submask. If row r is flat in {0,6}, then all later rows stay flat, and b(T,0)=1 if and only if the literal apex is 6. The carry sum stops before row r, and only its terms with unlike input parities are enabled.

## Exactly how much the parity phase tells us about the comparison addresses

Use the prime half-offset parity u, so v_t=Delta^(t+1)u. Let d=r+1; the phase condition is Delta^d u=0. The flag enabling the comparison (t,i) is v(t+1,i), namely the linear form Delta^(t+2)u at i. Within the Pascal cone write k=t+2. The potentially nonzero flag set is

    2 <= k <= r,  i subset (T+1-k).

We use flags only to tell whether a comparison is needed; the result of an enabled comparison still depends on the unsigned half-gap word.

In the phase dual F_2[Delta]/(Delta^d), this flag is Delta^k(1+Delta)^i. Different k give distinct forms (their leading degree is k). For the same k they agree exactly when i agrees modulo the least power of two at least d-k. To see this, if i-j is nonzero, the first nonconstant term of (1+Delta)^(i-j) has degree 2^v2(i-j); this is the first nonzero difference unless it is truncated. This characterization works with arbitrarily large nonnegative shifts.

The combined flag map has rank exactly d-2: all flags are multiples of Delta^2, while the i=0 flag at each k=2 through r gives all of Delta^2 through Delta^r. Its two-bit kernel is precisely the period-two phases. Thus it reads every phase bit relevant to scheduling directed comparisons, and only those bits. This result neither makes those comparisons independent nor claims that every flag phase is admissible over the primes.

For an unrestricted uniform phase, let M_(k,j) be the number of submasks in the above display in a residue j modulo the least power of two at least d-k. Then the number of enabled comparison addresses has mean (sum M)/2 and variance (sum M^2)/4. Distinct nonzero forms over F_2 are pairwise independent; repeated shifts must be counted with their full multiplicities.

| Flat row r | Apex depth T | Potential addresses | Distinct nonzero flags | Rank | Mean enabled | Variance |
|---:|---:|---:|---:|---:|---:|---:|
| 93 | 117 | 1488 | 1129 | 92 | 744 | 613 |
| 93 | 122 | 1608 | 1173 | 92 | 804 | 777 |
| 92 | 123 | 1592 | 1106 | 91 | 796 | 641 |
| 92 | 127 | 1798 | 1276 | 91 | 899 | 751 |
| 92 | 128 | 1922 | 1393 | 91 | 961 | 805 |
| 92 | 145 | 1888 | 1118 | 91 | 944 | 1208 |
| 92 | 180 | 2062 | 811 | 91 | 1031 | 1717 |

This gives a parity-phase-driven comparison mask and an exact final signed read. The arithmetic elimination of all enabled-apex-six comparisons remains open. For actual candidates the mask comes from the requisite flat row by the cited result; the table's moments refer only to the uniform linear phase bank.

## Replay

The replay checks the carry formula over 4,000 bounded integer inputs, checks the two short residue witnesses, and compares the period rule with explicit truncated polynomial forms.

```js
console.log((()=>{

const sub=n=>{const a=[];for(let i=n;;i=(i-1)&n){a.push(i);if(!i)return a;}};
const xorAt=(a,S)=>S.reduce((v,j)=>v^a[j],0);
function read(a){
 const T=a.length-1; let bit=xorAt(a.map(x=>(x>>1)&1),sub(T));
 for(let t=0;t<T;t++){
  const S=sub(T-1-t);
  bit^=S.reduce((b,j)=>b^(((a[j]^a[j+1])&1)?Math.min(a[j],a[j+1])&1:0),0);
  a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 }
 if(bit!==((a[0]>>1)&1))throw Error("second bit");
 return a[0];
}
let seed=12345;const rng=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let k=0;k<4000;k++)read(Array.from({length:1+(rng()%91)},()=>rng()%512));
if(read([1,2,1])!==0||read([1,2,9])!==6)throw Error("raw seed");
const walk=(r,T)=>{let N=0,V=0,D=0;
 for(let k=2;k<=r;k++){
  const S=sub(T+1-k),m=2**Math.ceil(Math.log2(r+1-k)),bins=new Map(),evals=new Map();
  for(const i of S){const f=sub(i).filter(j=>k+j<=r).reduce((a,j)=>a|(1n<<BigInt(k+j)),0n);let m1=i%m;
   if(bins.has(m1)&&bins.get(m1)[1]!==f)throw Error("shift formula");if(evals.has(f)&&evals.get(f)!==m1)throw Error("shift converse");
   bins.set(m1,[(bins.get(m1)?.[0]||0)+1,f]);evals.set(f,m1);}
  N+=S.length;D+=bins.size;for(const [v] of bins.values())V+=v*v;
 }
 return [r,T,N,D,r-1,N/2,V/4];};
for(let r=2;r<=20;r++)for(let T=r;T<=r+15;T++)walk(r,T);
return [[93,117],[93,122],[92,123],[92,127],[92,128],[92,145],[92,180]].map(a=>walk(...a));

})());
```

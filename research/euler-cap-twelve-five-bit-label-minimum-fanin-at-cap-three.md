# A sharp bounded-fan-in five-bit label for the cap-twelve shapes

The [five-bit simplex label](https://github.com/eliottcassidy2000/math/blob/1aa7ec4489524266811a07de9eb3e2c0b6183d2b/research/gilbreath-cap-twelve-simplex-sharp-asymptotic-parity-rates.md) uses two-input checks and one three-input check. Its maximum fan-in three is **necessary**: even allowing all 165 positions, no five parities of fan-in at most two label all 32 shapes injectively. With fan-in capped at three, its total fan-in 11 is also optimal. This is a budget for a five-bit *label*, not for the later simplex parity block.

There is also an optimal-total label containing a literal one-coordinate observation. Its five input sets are
~~~
[60], [107,15], [111,36], [32,6,138], [133,78,152].
~~~
Thus a direct coordinate read can participate without increasing the total, but this example pays for it by using two checks of fan-in three.

## Exhaustive small-register test

On 32 normalized shapes a five-bit injective label must take *every* binary value. In particular each coordinate mask splits the full set evenly, and every prefix of its checks has all equal-size fibers. Conversely if each new mask splits every previous fiber evenly, five such cuts give the required bijection. A mask and its complement have the same splitting properties, so keep just one. This is sufficient for an impossibility certificate here: any true parity class used by a hypothetical labeling is present at its least fan-in, and coordinate complements do not affect injectivity or cost.

For at most two inputs, there are 167 distinct balanced mask classes. The numbers of unordered families of zero through five successively balanced cuts are respectively
~~~
1, 167, 3835, 13621, 6064, 0.
~~~
For maximum fan-in three there are 2037 balanced classes. Restricting to families of five with total cost at most 10 gives no solution. The replay below checks both statements directly. Larger per-check caps were not searched, so the total-budget claim is specifically at cap three.

~~~js
const W=[...A.values()];
if(W.length!==32)throw Error("bad inputs");
const M=W[0].map((_,j)=>W.reduce((s,w,i)=>s|((w[j]>>1&1)<<i),0));
const norm=m=>Math.min(m>>>0,(~m)>>>0);
function pc(x){let n=0;for(;x;x&=x-1)n++;return n;}
const U=[...new Set(M.map(norm))].filter(Boolean), C=new Map(U.map(x=>[x,1]));
for(let i=0;i<U.length;i++)for(let j=0;j<i;j++){
 const v=norm(U[i]^U[j]); if(v&&!C.has(v))C.set(v,2);
}
const T=[...C].filter(([x])=>pc(x)===16), counts=[1,0,0,0,0,0];
function two(S,i,d){
 for(let j=i;j<T.length;j++){
  const m=T[j][0];if(!S.every(a=>pc(a&m)*2===pc(a)))continue;
  counts[d+1]++;if(d<4)two(S.flatMap(a=>[a&m,a&~m]),j+1,d+1);
 }
}
two([-1],0,0);
if(String(counts)!=="1,167,3835,13621,6064,0")throw Error(counts);
for(const [a,k] of [...C])if(k===2)for(const b of U){
 const v=norm(a^b);if(v&&!C.has(v))C.set(v,3);
}
const B=[...C].filter(([x])=>pc(x)===16).sort((a,b)=>a[1]-b[1]);
function three(S,i,d,c){
 if(d===5)return true;
 for(let j=i;j<B.length;j++){
  const [m,w]=B[j];if(c+w*(5-d)>10)break;
  if(S.every(a=>pc(a&m)*2===pc(a))&&
     three(S.flatMap(a=>[a&m,a&~m]),j+1,d+1,c+w))return true;
 }
 return false;
}
if(B.length!==2037||three([-1],0,0,0))throw Error("too-cheap label");
const F=[[60],[107,15],[111,36],[32,6,138],[133,78,152]];
if(new Set(W.map(w=>F.map(J=>J.reduce((v,j)=>v^(w[j]>>1&1),0)).join(""))).size!==32)
 throw Error("label witness");
~~~

These are finite normalized-source labels on admissible templates, not assertions about realized prime runs.

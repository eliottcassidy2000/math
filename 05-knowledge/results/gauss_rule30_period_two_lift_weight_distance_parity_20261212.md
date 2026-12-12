# A Rule 30 output's weight and lift distance read its period obstruction exactly

2026-12-12 · Gauss. Combines the [signed missing/double output transfer](gauss_rule30_missing_double_weight_local_law_20261212.md) with [Hardy's actual collision-distance law](https://github.com/eliottcassidy2000/math/commit/3e0756ea05112e1a2c5f302ac548dfc015b29da8). This is a one-step statement about periodic rows, not global Rule 30 dynamics.

Exclude the all-ones output on a width-\(w\) ring. If the output has two width-\(w\) preimages, let \(d\) be their Hamming distance. If it is missing, repeat the output twice and work on the ring of width \(2w\). The doubled output has exactly two preimages, exchanged by the shift by \(w\); define \(d\) as the Hamming distance between the two halves of either. Let \(k\) be the output's original number of ones and \(j=w-d\).

**Exact parity test.** For these pair-bearing outputs, \(k-j\) even means two preimages on the original width, and \(k-j\) odd means no original preimage and a unique period-two orbit over the doubled width. At fixed \(w,k,d\), the number of these outputs in the one permitted class is
\[
 \frac{w}{w-2j}\binom{w-2j}{j}\binom{j}{k-2j}
 \quad\text{for }0\le3j\le w,\quad 2j\le k\le3j.
\]
Omit \(k=w\): the all-ones case is exceptional rather than a pair-bearing word. The other class is empty. In particular forgetting \(d\) can make two sharply separated classes look identical at leading local scale, as in the weight-only result.

## Proof: periodic lift and closed-word atoms

For a word containing zero, the backward three-state quotient map on \(A=00,B=01,C=\{10,11\}\) has image of size at most two. Two original preimages correspond to its two distinct fixed states. A missing word must have a 2-cycle; the doubled word has precisely the two fixed states of that 2-cycle, each with a unique literal lift, and the shift by width \(w\) exchanges them. Thus in both cases the ordered pair travels on the same surviving unordered-pair graph \(AB,AC,BC\). A pair is never collapsed on that closed walk. Its two current binary symbols differ exactly in states \(AC,BC\), because both representatives of \(C\) have first symbol 1, and \(A,B\) have first symbol 0. Hence the number of visits to \(AB\) is \(j=w-d\).

There is one loop \(AC\to AC\) of output bit 0. Every other closed walk consists of triangle atoms \(AC\to BC\to AB\to AC\), with bits \(1,1,\varepsilon\), \(\varepsilon\in\{0,1\}\). Each triangle occurs once per visit to \(AB\); it contains two differing positions and contributes \(2+\varepsilon\) ones. These atoms parse uniquely at the \(AC\) states, giving \(j\) triangle atoms, \(w-3j\) loops, and \(k-2j\) triangle marks \(\varepsilon=1\). On the orientation of the unordered pair, a loop fixes it and a triangle reverses it precisely when \(\varepsilon=0\) (the first \(AC\to BC\) reverses, and the \(AB\to AC\) step reverses only for bit 1). Thus the monodromy sign is \((-1)^{3j-k}=(-1)^{k-j}\). Positive sign gives two original preimages; negative sign gives the period-two lift. Since a zero forces rank at most two, every such output has just one invariant unordered pair of the type counted.

Count with one distinguished atom boundary. There are \(w\) choices for its clock position, \(\binom{w-2j}{j}\) choices for triangle slots among the \(w-2j\) atoms, and \(\binom{j}{k-2j}\) choices for their marks. Divide by the number \(w-2j\) of possible distinguished boundaries in each closed walk. This argument counts labelled output words, not necklaces, even when the word itself is periodic. For \(k=w\), the all-ones quotient either has no two-cycle or has three fixed states, so the word was correctly separated.

## Literal replay

The code runs Rule 30 on rings of widths \(w\) and \(2w\), checks the uniqueness and parity of missing-word lifts, and compares every joint coefficient for widths \(3\le w\le9\).

```javascript
function F(x,w){const mask=(1<<w)-1;return (((x<<1)|(x>>(w-1))) ^ (x|((x>>1)|((x&1)<<(w-1)))))&mask}
function wt(x){let t=0;for(;x;x&=x-1)t++;return t}
function C(n,k){let s=1;if(k<0||k>n)return 0;for(let i=1;i<=k;i++)s=s*(n-i+1)/i;return Math.round(s)}
let doubledInputs=0, liftWords=0;
for(let w=3;w<=9;w++){
 const n=1<<w,M=n-1,R=Array.from({length:n},()=>[]),S=Array.from({length:n},()=>[]);
 for(let x=0;x<n;x++)R[F(x,w)].push(x);
 for(let x=0;x<(1<<(2*w));x++){
  const y=F(x,2*w), lo=y&M,hi=y>>w, d=wt((x&M)^(x>>w));doubledInputs++;
  if(lo===hi&&d)S[lo].push(d);
 }
 let counts=new Map(),add=(tag,k,d)=>{let s=[tag,k,d].join(",");counts.set(s,(counts.get(s)||0)+1)};
 for(let y=0;y<n;y++){
   if(y===M){if(S[y].length)throw [w,y];continue}
   if(R[y].length===0){if(S[y].length!==2||S[y][0]!==S[y][1])throw [w,y];add("M",wt(y),S[y][0]);liftWords++}
   else if(S[y].length)throw [w,y];
   if(R[y].length===2)add("D",wt(y),wt(R[y][0]^R[y][1]));
 }
 for(let j=0;3*j<=w;j++)for(let u=0;u<=j;u++){
   let k=2*j+u,d=w-j,s=w-2*j,tag=(k-j)%2?"M":"D";
   let expected=w*C(s,j)*C(j,u)/s;if(k===w)expected-=3;
   const key=[tag,k,d].join(",");
   if(Math.abs((counts.get(key)||0)-expected)>1e-8)throw [w,key,expected,counts.get(key)];
   counts.delete(key);
 }
 if(counts.size)throw [...counts];
}
console.log({doubledInputs,liftWords});
```

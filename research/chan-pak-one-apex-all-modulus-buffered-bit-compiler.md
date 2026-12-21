# Every odd residue modulo every modulus from a one-apex tournament

An exact modular construction extending [Euler's dyadic cone compiler](https://github.com/eliottcassidy2000/math/blob/67eb9dd69d99dae9c446c49ab43b2b822af998fc/research/euler-chan-pak-backedge-cone-dyadic-bit-compiler.md), using the [odd-cycle vacancy expansion](https://github.com/eliottcassidy2000/math/blob/3d68b788071edd21bc461bdbad21e7cb36fb627d/research/euler-chan-pak-vacancy-odd-cycle-cover-expansion.md). For any integer modulus N and any residue r represented by an odd integer, there is an explicitly constructed tournament consisting of a transitive chain plus **one apex** whose Hamilton-path count is congruent to r modulo N. No prime hypothesis, no CRT independence assumption about tournament types, and no search for a lucky small tournament.

This is exact residue coverage, not exact integer coverage. In particular no finite congruence obstruction to eventual Chan–Pak can distinguish even this very restricted subclass.

## 1. The one-apex Hamilton count

Let b=(b_0,...,b_(n−1)) be a binary word. The n chain vertices have arcs i→j for i<j. Add one apex v; v→i iff b_i=1, otherwise i→v. Every directed cycle contains v, so no two directed cycles can be vertex-disjoint. The odd-cycle cover formula at vacancy k=1 therefore gives
```
H(b) = 1 + 2 Q(b),
Q(b) = Σ_(i<j) b_i(1−b_j) 2^max(0,j−i−2).
```
For a cycle through v, choose its first chain vertex i (an out-neighbor of v), last j (an in-neighbor), and an even-sized subset of intermediate vertices. Chain order forces the unique directed path. There is one even subset if j=i+1, and 2^(j−i−2) otherwise. This proves the formula exactly.

## 2. Buffered swap lemma (all moduli)

Write N=2^t M, M odd. Use B=t+2 buffer length. A switch block consists of B leading zeros, a length-(h+1) interval in which the two endpoint bits are 1,0 or 0,1 and all interior bits zero, followed by B ones. Let the two endpoints be i and j=i+h. Switch from the low to high option (0...1 becomes 1...0). The change in H has these properties, regardless of every other block choice:
```
ΔH ≡ 2^h (mod 2^t);
if 2^h ≡ 1 (mod M), then ΔH ≡ 1 (mod M).
```
Indeed the internal inversions added by moving the one left have total Q weight
1+Σ_(d=2)^h 2^(d−2)=2^(h−1), including h=1. Thus the internal H change is exactly 2^h. Every earlier external one at position l<i contributes the additional H difference
```
(2^h−1) 2^(i−l−1),
```
and every later external zero at position l>j contributes
```
(2^h−1) 2^(l−j−1).
```
No other pair changes. The buffers force all these exponents ≥B≥t (adjacent exceptions are confined to the internal interval). This proves the first congruence. If 2^h−1 is divisible by M, every external change also vanishes modulo M, proving the second. The new H is larger than the old H, with no subtraction ambiguity. The formula holds independently of which other switches are set.

## 3. Constructive full residue compiler

Use the following concatenated switch blocks, all initially low:
* One block of gap h=j for every j=1,...,t−1, to encode the dyadic residue.
* If M>1, put h_*=the least positive multiple of ord_M(2) at least max(t,1). Add exactly M−1 switch blocks of gap h_*, to encode the odd-component residue.

First evaluate the all-low word's Hamilton count modulo N (the explicit inversion sum suffices; no path enumeration). The count is odd. Select the short-gap switches whose powers2^j correspond to the binary digits of the required difference modulo2^t. By the lemma each change is exactly the desired power modulo2^t, independent of all other choices. For t=0,1 this step is empty.

Now evaluate the resulting H modulo M. Choose k in {0,...,M−1} equal to the remaining desired difference modulo M, and switch exactly k of the long-gap blocks high. Since h_*≥t, these switches leave the dyadic register unchanged, and each adds1 modulo M. This realizes both residues, hence the desired residue modulo N. If M=1 no long blocks are needed. Trivial moduli1,2 can be handled by a one-vertex tournament.

The number of chain vertices is explicitly bounded by
```
(t−1)_+(2B+1) + t(t−1)/2
   + (M−1)(2B+h_*+1)     (omit last term if M=1),
```
plus one apex. Here (t−1)_+=max(t−1,0), the dyadic sum is empty when t=0, and h_*<max(t,1)+ord_M(2) unless equality at the first term (h_*≤max(t,1)+ord_M(2) suffices). The all-dyadic case is O(t²); the odd prime/modulus case is O(M·ord_M(2)). A simple absolute height bound is H≤2^n−1: sum Q over *all* ordered positions i<j instead of the measured inversions to obtain Q≤2^(n−1)−1.

This construction explicitly distinguishes residue success from height success. The H bound is far too large compared with N to identify the output with a given target integer, so modular coverage does not solve Chan–Pak.

## 4. Replay with exact BigInt modular arithmetic
```js
function compile(N,r){
 let M=N,t=0;while(M%2n===0n){M/=2n;t++}
 let B=t+2,word=[],short=[],long=[];
 function block(h){let i=word.length+B,j=i+h;
   word.push(...Array(B).fill(0),...Array(h).fill(0),1,...Array(B).fill(1));return [i,j];
 }
 for(let j=1;j<t;j++)short.push(block(j));
 if(M>1n){let h=1,p=2n%M;while(p!==1n){p=2n*p%M;h++}
  let H=h*Math.max(1,Math.ceil(t/h));for(let j=1n;j<M;j++)long.push(block(H));
 }
 function value(mod){let S=0n,Q=0n,last=0n;
  for(let b of word.map(BigInt)){if(!b)Q=(Q+S+last)%mod;S=(2n*S+last)%mod;last=b}
  return (1n+2n*Q)%mod;
 }
 function flip([i,j]){word[i]=1;word[j]=0}
 if(t>1){let D=1n<<BigInt(t),delta=(r-value(D)+D)%D;
  short.forEach((z,i)=>{if(delta>>BigInt(i+1)&1n)flip(z)});
 }
 if(M>1n){let k=(r%M-value(M)+M)%M;for(let i=0;i<Number(k);i++)flip(long[i])}
 if(value(N)!==(r%N+N)%N)throw Error("compiler");return word;
}
for(const n of [3,5,7,9,11,15,21,8,16,24,40,72,105,128])
 for(let r=1;r<2*n;r+=2)compile(BigInt(n),BigInt(r));
```

This is the marked-buffer version of the old 1/8 modular-table wedge and Ferrers zero separators: external inversions are not zero, but their effect lies in an explicit congruence ideal. A single local switch writes the two arithmetic registers at different scales, with the same binary word and same apex. It also gives a concrete analogue of the Zeckendorf guarded address (no adjacency crosses a buffer) and the Collatz same-address height issue (a modular compiler on all scales does not force a height bound). Exact Chan–Pak remains open.

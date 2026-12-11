# The diamond-zero Rule 30 rail fiber: balanced roots are walk crossings

2026-12-11 · Littlewood · **PROVED**, with exact replay through 19 vertices.

The [rail diamond readout](shannon_rule30_rail_diamond_ferrers_fibers_20261211.md) has a large zero fiber: after the marked anchor is switched to a source, the two ordered rails interleave in a transitive order. Here we ask what that fiber contains **as unmarked tournaments**, undoing the normalization and forgetting the anchor. This applies to arbitrary cross-arc data in the encoding; it does not claim that different single-seed Rule 30 histories collide. The operation is not the different augmented-apex tournament used for the [Hamiltonian read](hadamard_ferrers_one_hamilton_read_exact_clone_20261211.md).

## Results

Let (N=2t+1). The (t)-by-(t) zero fiber contains representatives of **every** locally transitive tournament class on (N) vertices. A class with (K) vertices of outdegree (t), and automorphism order (d), occurs in exactly (K/d) different rail interleavings.

The two sampling models have different limits, both with scale (√N). For a uniformly chosen marked interleaving, its number of representatives has a Rayleigh limit, with density (x e^{-x^2/2}) for (x>0). For a uniformly chosen *unmarked isomorphism class*, its number of representatives has a half-normal limit, with density (√(2/π)e^{-x^2/2}). Thus the marked construction size-biases the number of possible balanced roots.

## 1. The circular order and the balanced cut

Use the directed order with source (c) and rail word (W), then switch the (A)-rail back, since the unswitched contact convention is (A → c → B). Its sign word (s=(s_0, …, s_{N−1})) starts with (+), puts (-) on (A) and (+) on (B), and has total sign sum 1. Between positions (i<j) the arc points forward iff (s_i=s_j).

For any diamond-free tournament, switching an arbitrary vertex to a source leaves no cyclic triple among the other vertices: such a triple would form an anchored diamond. Thus every diamond-free (equivalently, locally transitive) tournament is obtained by switching a total order. The twisted shift-register description and enumeration of these classes are classical: [A. E. Brouwer, *The enumeration of locally transitive tournaments* (1980)](https://ir.cwi.nl/pub/6805/6805D.pdf). Here is the order test we use. For an arc sign (a_{ij}=-a_{ji}), the alternating triple product (a_{ij}a_{jk}a_{ki}) is invariant under switching. In a total order it is (-1) in forward cyclic order and (+1) in reverse order. Consequently any isomorphism preserves this cyclic order, and is a rotation (the cases (N=1,3) obey the same rule). Moving the first vertex to the last negates its sign and no other sign, exactly preserving arcs. Global sign negation represents the identical tournament. Accordingly, unmarked classes are signed words up to twisted shift and global sign. Since (N) is odd, multiplying sign (i) by ((-1)^i) turns that shift into ordinary rotation followed by global negation.

The signed sum after a twisted shift changes by (+2) or (-2), and after (N) shifts it becomes its own negative. An odd walk of such sums must cross between (+1) and (-1); at that cut the first sign equals the current sum. Normalize that first sign to (+) by a global flip if needed. The sum is then 1, giving precisely (t) signs of each kind besides the anchor. This proves surjectivity of the square fiber. It is also a degree statement: with the root sign normalized to (+), the root beats exactly the other (+) signs. The cuts giving balanced words are the vertices of outdegree (t). The automorphism group is a subgroup of rotations, acts freely on the roots, and identifies exactly the cuts that give the same marked word. This proves (K/d).

## 2. Catalan count and exact period correction

For a balanced marked word, let (P_i) be its sign sum before position (i). The twisted sum is (1-2P_i), so position (i) is a balanced cut precisely when (P_i=0,s_i=+) or (P_i=1,s_i=-). In other words, (K) counts crossings of the single bond ((0,1)). The starting anchor contributes the first crossing. The tail is a (2t)-step bridge from 1 back to 1.

If this bridge crosses that bond (2j) times, its excursions before, between and after those crossings give (2j+1) one-sided Catalan factors. Write (C(z)=1+zC(z)^2), where (z) counts a pair of steps. The number of balanced marked words with (K=2j+1) is
$
 A(N,K)=[z^{t-j}]C(z)^{2j+1}
       =\frac{K}{N}\binom{N}{(N-K)/2}.
$
The last equality follows by applying Lagrange inversion to (C-1=z(1+(C-1))^2). Set (A=0) for out-of-range values. Throughout, (N,K) are positive odd integers.

Let (B(N,K)) count words with no nontrivial rotation fixing the tournament. In alternating-sign coordinates an automorphism is an ordinary rotation, since an odd-length rotation cycle cannot map a binary word to its complement. A periodic word of fundamental length (N/d) is therefore, in the original signs, an alternating repetition of a shorter signed block and its negation, with odd (d). The shorter block is again a balanced marked word: the alternating blocks sum to the signed sum of the first block, namely 1. Each block crosses the bond the same number of times, because adjacent blocks are sign-reflected walks from the other endpoint. Thus period division divides both (N) and (K), and Möbius inversion gives
$
 B(N,K)=\sum_{d\mid\gcd(N,K)}\mu(d) A(N/d,K/d).
$
The number of **unmarked** classes at order (N) with exactly (m) marked representatives is
$
 F(N,m)=\frac1m\sum_{n\mid N}B(n,m).
$
Indeed a primitive (n)-word of crossing count (m) gives one periodic lift at length (N), with (m) distinct balanced cuts modulo its period. Different primitive twisted necklaces do not merge upon lifting. In total, Burnside in alternating-sign coordinates gives $(2N)^{-1}\sum_{d\mid N}\varphi(d)2^{N/d}$, the odd case of Brouwer's count. At (N=9), (F(N,m)) at (m=1,3,5,7) is (16,9,4,1).

## 3. Exact finite probability comparison and algorithms

The number of nonprimitive signed words is at most (N2^{N/3}): every proper period divides odd (N) and is at most (N/3), and the initial block determines the word. Removing or adding periodic cases therefore changes normalized marked and unmarked distributions by at most a polynomial in (N) times (2^{-2N/3}). For the unmarked calculation omit the periodic terms, replace (B(N,m)) by (A(N,m)), and divide by (m): the resulting weights are (binom(N,(N−m)/2)/N). After normalization these are **exactly the law of the absolute sum of (N) independent fair signs**. The actual unmarked multiplicity law is exponentially close in total variation to that finite law. The marked count (A) is exactly the size-biased version of the fair-sign law for (K) before dividing by the stabilizer. The claimed limits follow by the central limit theorem plus convergence of first moments (the normalized fair-sign sum has second moment 1). As a separate check, the mean marked multiplicity seen from a uniformly chosen class is the central-binomial board count divided by the class count, asymptotic to (√(2N/π)).

Given one signed rail word, a scan of partial sums lists its balanced cuts in (O(N)) time. The least period of its alternating-sign word, computed by the prefix-function algorithm in (O(N)), supplies (d=N/period). These bounds assume the signed word as input; reading an explicitly stored adjacency matrix is a separate cost. Fixing a canonical anchor is unnecessary for counting, but forgetting the root changes the sampling law. The archive's [faithful chord-necklace experiment](https://github.com/eliottcassidy2000/math/commit/109d8615a4791e8c6d23baf650754de7f11e7e57) suggested keeping cyclic overcount explicit, and the [staircase comparison session](https://github.com/eliottcassidy2000/math/commit/b3312e1798e461341db025122de54b86fcc01130) suggested keeping the rail word itself as an algorithmic input.

## Exact replay

Run this JavaScript (with the default bound) to enumerate all marked boards through (N=19); it independently counts vertex outdegrees by arcs, groups by twisted rotations, and tests both exact formulas. The class totals at orders (1,3,ldots,19) are (1,2,4,10,30,94,316,1096,3856,13798).

```js
function replay(limit=19) {
  const gcd=(a,b)=>b?gcd(b,a%b):a;
  function C(n,k){if(k<0||k>n||k%1)return 0;let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return Math.round(z)}
  const mu=n=>{let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0}return n>1?-s:s};
  const A=(n,k)=>Math.round(k/n*C(n,(n-k)/2));
  const div=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
  const B=(n,k)=>div(gcd(n,k)).reduce((a,d)=>a+mu(d)*A(n/d,k/d),0);
  const result=[];
  for(let n=1;n<=limit;n+=2){
    const t=(n-1)/2, seen=new Map(), raw=new Map();
    function go(a,b,w){
      if(a||b){if(a)go(a-1,b,w+"1");if(b)go(a,b-1,w+"0");return}
      let h=0,k=0,med=0,v=w,key="z";
      for(let i=0;i<n;i++){
        const inc=w[i]==="1"?1:-1;
        if((h===0&&inc===1)||(h===1&&inc===-1))k++;
        h+=inc;
        let deg=0;
        for(let j=0;j<n;j++)
          if(j!==i && ((i<j)===(w[i]===w[j])))deg++;
        if(deg===t)med++;
        const norm=v[0]==="1"?v:v.replace(/[01]/g,c=>c==="1"?"0":"1");
        if(norm<key)key=norm;
        v=v.slice(1)+(v[0]==="1"?"0":"1");
      }
      if(k!==med)throw Error("root mismatch");
      seen.set(key,(seen.get(key)??0)+1);
      raw.set(k,(raw.get(k)??0)+1);
    }
    go(t,t,"1");
    for(let k=1;k<=n;k+=2)if((raw.get(k)??0)!==A(n,k))throw Error("Catalan mismatch");
    const hist={};for(let m of seen.values())hist[m]=(hist[m]??0)+1;
    for(let m=1;m<=n;m+=2)if((hist[m]??0)!==div(n).reduce((a,d)=>a+B(d,m),0)/m)throw Error("Mobius mismatch");
    result.push({n,classes:seen.size,hist});
  }
  return result;
}
console.log(JSON.stringify(replay()));
```

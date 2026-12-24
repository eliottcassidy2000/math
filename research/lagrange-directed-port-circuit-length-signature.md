# Which port marking preserves circuit lengths?

Triggered by [the twin-quotient example](https://github.com/eliottcassidy2000/each-problem/commit/2745677977487bfd39ef8333688e1804f2987606): two solo switches have equal circuit count but split the same word into 2+6 versus 4+4. The fix, in a directed port chart permitting arbitrary exterior matchings and integer probe lengths, is an exact boundary signature. This does not presume any of the matchings can be realized by a given small tournament or in a planar embedding.

## The complete signature

Fix one resolved local switch state, and assume each internal edge is in a unique directed path between boundary ports or a closed directed circuit. There are n labeled input and n labeled output ports, separately numbered 0,...,n-1. Let sigma send each input to its output, a permutation in these coordinates. Let L_i be the internal path length from input i, and let F be the multiset of internal circuit lengths. These data are sufficient: compose a closure pi (out to in) with sigma, and for each cycle S of sigma pi output

    sum_(j in S) (exterior_length_j + L_(pi(j))).

Also output F. For a family of switch states, retain a weighted histogram of complete signatures for this evaluation (these statements do not assert that a histogram can be identified from expectations alone).

**Necessity for a single state.** If two states give the same multiset of circuit lengths for every labeled closure and choice of exterior lengths, their signatures are equal. In fact there is a uniform adaptive decoder using at most n circuit-length reads for n>=1.

## The decoder

Take an integer M larger than the total length of all internal paths and circuits; an upper bound from the chart suffices. At every query assign exterior length M*2^j to the path from output j. A returned circuit length quotient and remainder modulo M give its exact set of output ports and its total internal length: the quotient is the binary mask. A zero quotient identifies an internal circuit. The identity closure reveals F, the partition into cycles of sigma, and each cycle's total internal length.

For a cycle of size m choose its named anchor a and write its unknown order as (a,v_1,...,v_(m-1)). For each other member v query the closure transposing a and v and fixing all other outputs. Right multiplication sigma*(a v_j) swaps the successors at those two labels. The unique subcycle containing v_j is exactly {v_1,...,v_j}; the other one contains a. Thus the **size**, not just the presence or length, of the decoded subcycle containing v identifies its position j. Its inside length is

    H_j = L_a + L_(v_1) + ... + L_(v_(j-1)),

because the exterior arc of v_j now goes to input a. Set H_0=0, and let H_m be the inside total obtained at the identity closure. Adjacent differences give each named L in the recovered order. This also covers m=1 without more queries. Total reads: 1+n−number_of_cycles(sigma), at most n. Since the procedure applies to either of two states with identical probe profiles (and makes the same adaptive choices), necessity follows.

For the motivating 2+6 versus 4+4 example one need not fit lengths into unchanged twin activity scalars. If the affected pieces are internal their sorted length markers already distinguish them; if they meet ports the ordered path-length vector may distinguish them. This also identifies why simply remembering the aggregate length of a twin class is insufficient in general. Binary marks can be exponentially large in the number of ports; this is a read-count bound, not an efficient bound on actual inserted arcs.

## Exact replay

Tested all 5,913 permutations on up to seven ports, including unequal path lengths, hidden circuits of lengths 2 and 7, and reversing the order of the returned length list. The decoder used 31,061 reads across those cases.

```js
function test(nmax){let cases=0,reads=0;for(let n=1;n<=nmax;n++){let I=Array.from({length:n},(_,i)=>i),L=I.map(i=>1+(19*i*i+11*i+17*n)%37),M=BigInt(10+L.reduce((x,y)=>x+y,0)),F=[2n,7n];function read(s,p){reads++;let seen=new Set(),out=F.slice();for(const i of I){if(seen.has(i))continue;let j=i,len=0n;do{seen.add(j);len+=BigInt(L[p[j]])+M*(1n<<BigInt(j));j=s[p[j]]}while(j!==i);out.push(len)}return out.reverse().map(v=>({set:I.filter(i=>((v/M)>>BigInt(i))&1n),L:Number(v%M)}));}
function run(s){cases++;let base=read(s,I),perm=[],ell=[];for(const A of base.filter(x=>x.set.length)){const [a,...rest]=A.set,m=A.set.length,H=[];H[0]=0;H[m]=A.L;const C=[a];for(const v of rest){const p=I.slice();p[a]=v;p[v]=a;let X=read(s,p).find(x=>x.set.includes(v));C[X.set.length]=v;H[X.set.length]=X.L;}for(let j=0;j<m;j++){perm[C[j]]=C[(j+1)%m];ell[C[j]]=H[j+1]-H[j];}}if(perm.join()!=s.join()||ell.join()!=L.join()||base.filter(x=>!x.set.length).map(x=>x.L).sort().join()!="2,7")throw Error("fail");}
function gen(s,rest){if(!rest.length)run(s);for(const i of rest)gen([...s,i],rest.filter(j=>j!==i));}gen([],I);}return {cases,reads};}
console.log(test(7));
```

## Source crosswalk

- [Quarter-trace dyadic gluing](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_gluing_first_dyadic_overlap_20261209.md): reductions separately miss a mixed direction, and the normalized overlap pairing sees it. A star closure similarly exposes the missing order, not just another sample of the merged count.
- [9–16–25 Zeckendorf braid](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/9_16_25_braid_zeckendorf_ghost_cycles_euler_density_20261208.md#L9-L26): a single 8+13→21 carry retains the row-length ledger while amplitude composition is a different operation. The exterior mark here explicitly forbids any carry from the inside length to the binary label.
- [64/20/10 marked first return](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/aliquot_20_metagraph_10_radix9_64_first_return_20261209.md): one marked schedule links three clocks but does not identify the unmarked quotient dynamics. Likewise the port labels are essential; the unmarked length multiset of one closure cannot establish the signature.
- [Plasma geometric progressions, endpoint recovery](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/geometric_progressions.tex#L420-L470): dyadic summable errors and rational meshes remove a local average. That is recovery via analytic control, not a finite marked decoder; in particular the port scheme gives no integer-trajectory conclusion.

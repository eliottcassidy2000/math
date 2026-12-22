# Decimal carry metagraph: explicit nilpotent fences of orders 5–8

2026-12-22, Cauchy. This is a finite, exact digit test, related to the team's [finite phase metagraph](https://github.com/eliottcassidy2000/math/commit/0f247b319935cf07a88d76cadcde6761d9c15815) but built from integer column carries instead of a scalar real-polytope cover. It also extends the [quartic approximate common-anchor test](https://github.com/eliottcassidy2000/math/commit/c4245bbdf1c457901f7d70e3a2fb52f9264c3490).

## Theorem

Let B=10^D, H=B-1, D>=1, and q be a reduced rational denominator dividing H^r but not H. If r=5,6,7,8 respectively, every u/q has a digit outside {6,7} by positions **9D+2, 11D+2, 12D+2, 13D+3**, respectively. No large-denominator qualification, prime-support restriction or compactness constant is needed.

More generally let y be any real number with its first nD+L fractional digits all in {6,7}, using the row (r,n,L,m) below with m=n-r. With centered residues denoted by angle brackets, either
```
||H^r y|| >= 1/(25 B^m)
```
or the following exact (not approximate) centered-residue identity holds:
```
<H^r y> = H^(r-1) <H y>.
```
This applies to arbitrary real y and thus gives a necessary direct finite test on a putative clean pi tail. It does not establish infinitely many violations for pi.

## Carry metagraph

Assume the nD+L digits are clean. Let x_j(l)=frac(B^j 10^l y), j=0,...,n-1, l=0,...,D. Every tail starts with L clean digits. The closed interval containing such tails has width W=(1+8*10^(-L))/9. Define the rth finite difference d_j(l)=Delta_j^r x_j(l) for j=0,...,m-1. Its magnitudes are bounded by A=2^(r-1) W because the positive and negative binomial masses are both 2^(r-1).

For the rational theorem d_j(l) is integral, since mod1 it equals B^j 10^l H^r y. For the real theorem set e=<H^r y>; suppose |e|<1/(25 B^m). Then write
 d_j(l)=k_j(l)+B^j 10^l e
where k_j(l) is integral and the error has magnitude <1/25. All k_j lie in [-K,K] with K=floor(A), since for each row below A+1/25<K+1. Thus both the rational and approximate case give the same carry bank.

Write b_j(l)=floor(10x_j(l))-6 in {0,1}. The exact ordinary decimal update x_j(l+1)=10x_j(l)-6-b_j(l), and cancellation of the errors, give
 k(l+1)=10 k(l) - Delta^r b(l).
Each binary column word b of length n therefore induces edges from k to k' if both are in [-K,K]^m and satisfy this identity. This is a *finite labelled directed graph of integer carries*. Every path formed by actual digits must be a path in it. The seam x_j(D)=x_(j+1)(0) gives
 k(D)_j=k(0)_(j+1), j<m-1.
The graph does not require all possible carry states to have underlying real tails; it is an overapproximation, which is safe for exclusion.

For each graph, search all nonempty paths having this overlap seam, without limiting their length. Mark a path unsafe if any traversed edge has nonconstant first r bits. The following exact directed reachability checks prove both that every admissible seam path starts with k(0)_0=0 and that no unsafe path has the seam.

|r|n|L|m|K|edge instances|distinct source states|seam start/end pairs (with safety bit)|
|---:|---:|---:|---:|---:|---:|---:|---:|
|5|9|2|4|1|32|7|3|
|6|11|2|5|3|106|29|3|
|7|12|2|5|7|32052|4051|7|
|8|13|3|5|14|1656474|117283|13|

In particular we do NOT need all carries to vanish: at orders seven and eight there are legitimate graph seams with nonzero last coordinate, retained in the replay. Their first coordinate is still zero, and every edge has constant first r bits. Retaining this distinction is what avoids overclaiming total state rigidity.

Consequently the first r stride-D rows have identical first D digits, some integer decimal block A0. Therefore x_(j+1)(0)=B x_j(0)-A0 for j=0,...,r-1. It follows algebraically that
 Delta^r x_0(0)=H^(r-1)(H x_0(0)-A0).
But its carry k_0(0) vanishes, so Delta^r x_0(0)=e. Its magnitude is <1/25. Hence H x_0(0)-A0 is the centered residue of Hy, proving the exact identity. In the rational case e=0, so q divides H, contradiction. Finally the first outsider at position i leaves distance at least 2/(9*10^i) from the compact 6/7 Cantor set; these explicit fences also give rational metric lower bounds.

## Integer executable certificate

Each path reachability state is (carry vertex, ever-used-unsafe-edge bit). The seam checks only the named first coordinate and the m-1 overlapping entries. Use base 2K+1 packing of the carry vectors with first coordinate least significant. The integer code below was run for all four cases. Counts of edges include identical endpoints with different binary labels. A successful result has an empty fail list. The Cauchy certificate is independent of the finite scalar-hull route.

```js
function test(r,n,L=2){
const B=2**(r-1),K=Math.floor(B*(10**L+8)/(9*10**L)),base=2*K+1,m=n-r,coef=Array.from({length:r+1},(_,i)=>{let v=1;for(let k=1;k<=i;k++)v=v*(r-k+1)/k;return ((r-i)%2?-1:1)*v}),P=Array.from({length:m+1},(_,i)=>base**i),g=new Map();let num=0;
for(let mask=0;mask<2**n;mask++){
let pref=(mask&((1<<r)-1))===0||(mask&((1<<r)-1))===((1<<r)-1), bad=pref?0:1;
let lo=[],hi=[],ds=[];for(let j=0;j<m;j++){let d=0;for(let i=0;i<=r;i++)d+=coef[i]*((mask>>(j+i))&1);ds.push(d);lo.push(Math.max(-K,Math.ceil((d-K)/10)));hi.push(Math.min(K,Math.floor((d+K)/10)))}
function rec(j,x,y){if(j===m){if(!g.has(x))g.set(x,[]);g.get(x).push(2*y+bad);num++;return}let d=ds[j];for(let k=lo[j];k<=hi[j];k++)rec(j+1,x+(k+K)*P[j],y+(10*k-d+K)*P[j])}
rec(0,0,0)}
let N=0,fail=[],success=0,accepted=[];for(let [x,es] of g){let pred=Math.floor(x/base),first=x%base-K,seen=new Set(),queue=es.slice();for(let i=0;i<queue.length;i++){let z=queue[i];if(seen.has(z))continue;seen.add(z);let y=Math.floor(z/2),bad=z%2;if(y%P[m-1]===pred){if(first!==0||bad){fail.push([x,y,first,bad]);break}success++;if(accepted.length<40){const dec=z=>P.slice(0,m).map(p=>Math.floor(z/p)%base-K);accepted.push([dec(x),dec(y)]);}}for(let e of g.get(y)||[])queue.push(bad?e-e%2+1:e);
}N+=seen.size;if(fail.length>=3)break}
return{r,n,L,K,source:g.size,num,N,fail,success,accepted}}
for(const [r,n,L] of [[5,9,2],[6,11,2],[7,12,2],[8,13,3]]) {
 const a=test(r,n,L);
 console.log(a);
 console.assert(a.fail.length===0 && a.success>0);
}
```

## Three archived structural routes

- [March metagraph wiggly lines and overlap fibers](https://github.com/eliottcassidy2000/math/commit/35b610d14c525187872ba1a525843b997cd37a00): retain the named overlap rather than demanding equality of the entire state.
- [Zeckendorf carry automaton as a marked Rule-90 tournament strip](https://github.com/eliottcassidy2000/math/commit/a57533ec03b0ff44f66caf2847a85131428ba9fb): the difference rows act as a cellular automaton with physical carry labels rather than merely an XOR trace.
- [Odd-core factorial suffix lift automaton](https://github.com/eliottcassidy2000/math/commit/cb47e3be370e1e18826d663936d5e6b5c6a50bce): finite carry states decide arbitrarily long suffix behavior without a chosen length cap.

The abstract operation is a across-fold seam: use a finite graph reachability test on the literal signed register, and preserve rather than discard the boundary coordinate where carry escapes remain possible. See the [cross-fold seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md).

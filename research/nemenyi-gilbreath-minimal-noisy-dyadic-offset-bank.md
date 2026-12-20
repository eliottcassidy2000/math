# Exact nonadaptive noisy-read budget for the dyadic Gilbreath wall

For arbitrary edits supported on the first D half-gap parity bits, the [dyadic-offset tomography identity](https://github.com/eliottcassidy2000/math/blob/a70834dbf889ddddee72fee9e17a3d754d8da5da/research/cauchy-gilbreath-one-sided-wall-parity-tomography.md) needs D clean reads. With errors the minimal fixed bank looks different. The same offset can be read on different sufficiently deep dyadic rungs; each read counts separately and an adversary can corrupt at most the specified number of individual reports. Let delta=2t+e+1 for t wrong bits and e erased reports, and suppose delta≥2. Put L=the least power of two at least D.

* If D=L, the exact budget is delta L.
* If D<L and delta is even, the exact budget is delta L/2.
* If D<L and delta is odd, let ell be the number of leading ones in the log2(L)-bit expansion of D. The exact budget is ((delta+1)/2)L−L/2^ell.

For example, correcting one wrong report needs respectively 24,24,24,28,28,30,31,48 reads at D=9,...,16. Merely using all distinct offsets in one period cannot suffice, since the full-period minimum distance is one or two. Repeats here require *independent opportunities to read*, not independence of the errors; a common systematic error repeated without a bound is outside the model.

## Why the close competitors form cliques

Complement the offset address as in the tomography identity. Then the full period is the evaluation of a Boolean polynomial with monomials indexed 0 through D−1, by interpreting the binary digits of its index as the list of variables in that monomial. For a period of length 2H and D≤H this code consists of (u,u), where u belongs to the length-H prefix-D code. For H<D<2H it consists of (u,u+v), with arbitrary u of length H and v from the length-H prefix-(D−H) code. This follows by separating the highest-degree *address bit*, i.e. the variable of weight H, not by total polynomial degree.

No prefix with D<L contains a unit support: in the (u,u+v) case that would force v to be a unit in a proper smaller prefix, and in the duplicated case it is impossible directly. Classify weight-two words by regarding each such support as an edge. In (u,u+v), v=0 gives the diagonal pair for every address; nonzero v must have weight two and contributes every lift of its endpoint pair to the two halves. Thus each lower clique becomes a clique of twice its size. When D≤H, weight two occurs only by duplicating a unit of the shorter code; it gives opposite-half pairs if D=H and none if D<H. Consequently for H<D<L the cliques are exactly the congruence classes modulo L/2^ell, and every class has 2^ell members. Every pair in a class is an actual weight-two difference.

## Budget and construction

A bank with multiplicities w_i has worst-case correction exactly when its minimum weighted Hamming distance is at least delta. The pair supports force w_i+w_j≥delta for every distinct pair in each clique. For an even delta=2a, summing pairs gives a·size per clique, attained by constant a. For an odd delta=2a+1, a smallest weight at least a+1 gives no saving; if the smallest is m≤a, all other weights are at least 2a+1−m, so the total is minimized at m=a (for a pair, it is independent of m≤a). Use one a and all other a+1 in each clique. Every support of weight at least three then also has weight at least 3a≥delta; this includes delta=2 with a=1. For D=L the evaluation transform is invertible, so each offset has a unit difference and must be read delta times. To implement the copies without rereading the same physical cell, choose distinct sufficiently large dyadic depths with the same offset address.

The higher-distance proof keeps precisely the close pairs of the register rather than just the number of possible tapes, as in the [named tournament comparison fibers](https://github.com/eliottcassidy2000/math/blob/d1060649fc18cde951d480c5a8f62e1e398fdda3/research/tournament_c3_block_fiber_shuffle_and_queries_20261214.md). This result concerns arbitrary binary edits and noisy offset reports, not the integer gap sequence or the existence of a consecutive-prime window.

```js
const pc=x=>x.toString(2).replace(/0/g,"").length;
function encode(c,L){for(let h=1;h<L;h*=2)for(let j=0;j<L;j++)if(j&h)c[j]^=c[j^h];return c;}
const data=[];
for(let D=1;D<=16;D++){
 const L=2**Math.ceil(Math.log2(D)),w=Math.log2(L);
 let l=0;while(l<w&&(D>>(w-l-1)&1))l++;
 const a=new Set(),b=new Set();let min=Infinity;
 for(let i=1;i<2**D;i++){
 const C=encode(Array.from({length:L},(_,k)=>i>>k&1),L);
 const q=C.reduce((s,x)=>s+x,0); min=Math.min(min,q);
 if(q===2)a.add(C.flatMap((x,k)=>x?[k]:[]).join(","));
 }
 // Splitting the evaluation cube makes the freely varying group coordinates its top l bits.
 if(D<L){b.clear();for(let i=0;i<L;i++)for(let j=i+1;j<L;j++)if((i^j)%(L/2**l)===0)b.add([i,j].join(","));
 if(min!==2||a.size!==b.size||[...a].some(x=>!b.has(x)))throw Error(D);}
 data.push([D,L,l,D===L?3*D:2*L-L/2**l]);
}

console.log(data); // D, period, leading ones (proper prefixes), one-error budget
```

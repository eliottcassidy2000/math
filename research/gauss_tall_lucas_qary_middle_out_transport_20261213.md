# Exact middle-out transport for counting surviving Lucas windows modulo q

The [binary two-sided transport proof](https://github.com/eliottcassidy2000/math/commit/4bdb72ed2ed88f217ce12fd00cf10bc589bf680e) summarizes a completed interior block by an upper triangular map. Here the query is strengthened: instead of the parity of surviving windows, return their number modulo any q>=2, or the integer count. The input marks stay binary, and only the conserved output ring changes. This is an exact compositional counting theorem, not a prime/Gilbreath entry theorem.

**Theorem.** For a known length of k>=1 complete gaps, the minimal number of reusable middle-block states modulo q is

    2 + 2 min(k,q) + min(k-1,q-1).

It stabilizes at 3q+1 for k>=q. For integer counts it is 3k+1 at length k. If arbitrary length is not supplied, the modular transport monoid has exactly 4q states. These count distinguishable states under completions with at least one gap available on each side. The literal apex high bit is the q=2 specialization, not the nonbinary counts.

## Count and classify the maps
The same recurrence works as a count since each gap multiplies the old contribution by its left AND L and appends a distinct new window using the right prefix product R p. The matrix is M(L,R)=[[L,R],[0,R]], for L,R in {0,1}. It is one of 0, E=[[1,0],[0,0]], F=[[0,1],[0,1]], J=[[1,1],[0,1]]. The surrounding common core is a separate guard. Read products from right to left in chronological order.

- No singular letters gives J^k, the one fixed-length invertible map.
- E but no F or zero gives [[1,b],[0,0]], with b the number of initial J letters before the first E. Every integer b in [0,k-1] occurs, and nothing later changes b.
- F but no E or zero gives [[0,b],[0,1]], with b one plus the final run of J letters. Its range is [1,k].
- With both E and F, an E followed later by F annihilates, even through intervening J letters, because F J^t E=0. Otherwise every F precedes every E. Only the J run between the last F and first E matters, and the map is [[0,b],[0,0]], where b is one plus that run length, in [1,k-1]. A residue b=0 here is already the zero map.

Thus the integer families have sizes 1,k,k,k-1, with one additional zero. Modulo q the two middle ranges each hit min(k,q) residues, and the last range hits min(k-1,q-1) nonzero residues. The argument does not require a field or primality of q. Without a known length the invertibles J^k also contribute their full q-fold cycle, giving 4q.

## Minimality and three observable registers
For a map [[a,b],[0,c]], the initial stream begins at (1,1). In a preceding gap E produces (1,0) and F produces (1,1). A following gap E selects the first coordinate, and F the second. The three tests (prefix E/suffix E; prefix F/suffix E; prefix F/suffix F) therefore return a, a+b and c. These distinguish every pair of listed maps with equal context length. Conversely the map itself is a sufficient summary: extending either side just multiplies on that side. Even if q is composite, reading only proper-modulus projections can recover the map whenever their least common multiple is q; it cannot in general distinguish two b's differing by that least common multiple once all residues are attainable.

## Replay
The finite recurrence checked all reachable maps and the three-read fingerprints at each of 26 lengths for every q=2,...,17 and for integers: 442 exact tests.
```js
function run(q) {
 let S=new Set(["1,0,1"]),tests=0;
 const isInf=q===Infinity;
 const mod=x=>isInf?x:x%q;
 for(let k=1;k<=26;k++){
   const T=new Set();
   for(const v of S){
    const [a,b,c]=v.split(",").map(Number);
    for(let L=0;L<=1;L++)for(let R=0;R<=1;R++)
      T.add([L*a,mod(L*b+R*c),R*c].join(","));
   }
   S=T;
   const count=2+2*Math.min(k,q)+Math.min(k-1,q-1);
   if(S.size!==count)throw Error([q,k,S.size,count]);
   const fingerprints=new Set([...S].map(v=>{
     const [a,b,c]=v.split(",").map(Number);
     return [a,mod(a+b),c].join(",");
   }));
   if(fingerprints.size!==count)throw Error("lost report");
   tests++;
 }
 return tests;
}
console.log([...Array.from({length:16},(_,i)=>i+2),Infinity].reduce((a,q)=>a+run(q),0));
```

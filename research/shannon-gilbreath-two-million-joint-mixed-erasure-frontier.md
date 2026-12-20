# Joint prime-test / raw-read erasure frontier at two million gaps

[Euler's erased prime-test theorem](https://github.com/eliottcassidy2000/math/blob/4da21bdb854706ef40599fdcb1b0b0ee241d52f6/research/euler-gilbreath-two-million-one-erased-extra-prime.md) and the [six-pair physical support graph](https://github.com/eliottcassidy2000/math/blob/5e18c1ea79ebda2cacf39e6e9e211b0694a3028d/research/shannon-gilbreath-two-million-exact-six-pair-omission-graph.md) have an exact common refinement. Keep the inherited ten tests, and choose any added distinct prime tests and physical exact gap reads. For each bad cylinder record BOTH its complete rejection prime list F and its minimal true-gap difference support S. A cylinder is killed iff the chosen bank hits F or S. This follows by filling unspecified singleton blocks with actual path choices; the factor and support receipts must refer to the SAME prescribed options.

The 555 bad leaves give 97 distinct joint pairs. Remove componentwise supersets (F,S); only six clauses remain, shown as prime tests | zero-based raw sites:
```
151,112927 | 1094423,1094424
61,341501 | 1319944,1319945
11,1893757 | 1319942,1319943
11,23,61,341501,905719,1893757 | 1319942,1319945
11,17,53,521,35731,39983,1225361 | 1319932,1319935
11,23,31,53,61,409,341501,905719,1893757 | 1319942,1319946
```
This is the entire joint hypergraph for the row161 target, not a combination of separate marginal optima.

## Pareto frontiers

Costs (number of extra primes, number of exact raw reads). All base tests remain available. The third column counts all banks at the listed Pareto corner.

### Ceiling 1409, no erased addition

- (0,4): 8 banks; example primes {}, raw {1094423,1319932,1319942,1319944}
- (1,2): 4 banks; example primes {11}, raw {1094423,1319944}
- (2,1): 4 banks; example primes {11,61}, raw {1094423}
- (3,0): 1 banks; example primes {11,61,151}, raw {}

### Ceiling 1409, one arbitrary erased addition

- (0,9): 1 banks; example primes {}, raw {1094423,1094424,1319932,1319935,1319942,1319943,1319944,1319945,1319946}
- (1,6): 2 banks; example primes {11}, raw {1094423,1094424,1319932,1319942,1319944,1319945}
- (2,5): 16 banks; example primes {11,17}, raw {1094423,1094424,1319942,1319944,1319945}
- (3,4): 36 banks; example primes {11,17,61}, raw {1094423,1094424,1319942,1319944}
- (4,3): 24 banks; example primes {11,17,61,151}, raw {1094423,1319942,1319944}

### Unrestricted ceiling, no erased addition

- (0,4): 8 banks; example primes {}, raw {1094423,1319932,1319942,1319944}
- (1,2): 4 banks; example primes {11}, raw {1094423,1319944}
- (2,1): 8 banks; example primes {11,61}, raw {1094423}
- (3,0): 4 banks; example primes {11,61,151}, raw {}

### Unrestricted ceiling, one arbitrary erased addition

- (0,9): 1 banks; example primes {}, raw {1094423,1094424,1319932,1319935,1319942,1319943,1319944,1319945,1319946}
- (1,6): 2 banks; example primes {11}, raw {1094423,1094424,1319932,1319942,1319944,1319945}
- (2,5): 33 banks; example primes {11,17}, raw {1094423,1094424,1319942,1319944,1319945}
- (3,4): 168 banks; example primes {11,17,61}, raw {1094423,1094424,1319942,1319944}
- (4,3): 327 banks; example primes {11,17,61,151}, raw {1094423,1319942,1319944}
- (5,2): 224 banks; example primes {11,17,61,151,112927}, raw {1319942,1319944}
- (6,1): 62 banks; example primes {11,17,61,151,112927,341501}, raw {1319942}
- (7,0): 6 banks; example primes {11,17,61,151,112927,341501,1893757}, raw {}

In particular **seven additions still suffice after any one is erased without raising the ceiling 1409**: primes {11,17,61,151}, physical reads {1094423,1319942,1319944}. The seven-prime-only robust bank requires the ceiling 1,893,757. The mixed bank transfers its large-modulus cost into three named physical reads.

A direct lower proof for seven additions: the first, second and third joint clauses in the displayed table have disjoint mixed label sets, and each requires two hits. The fifth clause meets their union only at prime 11. It needs its own additional hit. With ceiling 1409 each of the first three clauses has only one available prime, so at least three raw reads are necessary. The exhibited bank attains both bounds. (Without erasure, each clause needs only one hit, and three total additions remain sharp.)

## Exact extraction and optimization

Use the local 17-cone replay in the previous support note. Replace the bad-leaf visit by a traversal carrying both lists: at block option (v,k), append factors(v,k) from the three-prime compiler, and diff(v,k) from the physical-support compiler. At each bad terminal record both sorted distinct lists. Minimize on joint inclusion, not separately. Assert 555 bad leaves, 97 distinct lists, six minimal entries as above. For independently verifiable frontier counts, the finite optimizer below enumerates all prime and raw subsets, compressing coverage at target h=1 or 2. In each exact capped coverage vector retain the smallest bank and count its ties, then combine the two types.

```js
const C=[[[151,112927],[1094423,1094424]],[[61,341501],[1319944,1319945]],[[11,1893757],[1319942,1319943]],[[11,23,61,341501,905719,1893757],[1319942,1319945]],[[11,17,53,521,35731,39983,1225361],[1319932,1319935]],[[11,23,31,53,61,409,341501,905719,1893757],[1319942,1319946]]];
function frontier(ceiling,h){
 const F=C.map(x=>x[0].filter(p=>p<=ceiling)),S=C.map(x=>x[1]);
 const compile=A=>{const U=[...new Set(A.flat())],M=new Map();for(let m=0;m<2**U.length;m++){let n=0,c=Array(A.length).fill(0);for(let i=0;i<U.length;i++)if(m>>i&1){n++;for(let j=0;j<A.length;j++)if(A[j].includes(U[i]))c[j]=Math.min(h,c[j]+1)}let k=c.join(""),o=M.get(k);if(!o||n<o.n)M.set(k,{c,n,count:1});else if(n===o.n)o.count++;}return [...M.values()]};
 let B=new Map();for(let a of compile(F))for(let b of compile(S))if(a.c.every((v,i)=>v+b.c[i]>=h)){let k=a.n+","+b.n,q=a.count*b.count;B.set(k,(B.get(k)||0)+q)}
 let L=[...B].map(([k,count])=>[...k.split(",").map(Number),count]);return L.filter(x=>!L.some(y=>y[0]<=x[0]&&y[1]<=x[1]&&(y[0]<x[0]||y[1]<x[1]))).sort((a,b)=>a[0]-b[0])
}
for(let ceiling of [1409,Infinity])for(let h of [1,2])console.log(ceiling,h,frontier(ceiling,h));
```

This finite certificate is about erasure of additional instruments, not loss of one inherited base modulus or an arbitrary erroneous report. No claim of a universal infinite deadline.

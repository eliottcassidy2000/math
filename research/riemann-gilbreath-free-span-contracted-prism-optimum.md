# Free-span Gilbreath: exactly 17 and 8 fixed reads under one lie

Fermat's [actual-prime eleven-gap prism certificate](https://github.com/eliottcassidy2000/math/blob/a1b72b5e719ab531e639ef21fc9b1084c4e2b3ab/research/fermat-gilbreath-actual-prime-eleven-gap-optimal-prism-bank.md) gives 18 fixed interval reads with free mod-12 labels, and leaves free exact span open. Here the optimum is **17** on eleven gaps (lengths 2–4 suffice) and **8** on five gaps (unrestricted lengths). If five-gap reads must have lengths 2–4, it remains **9**.

## Proof
Let H_0=0 and H_L be known, and regard a read as an edge carrying a potential difference. Contract endpoints 0 and L into one marked vertex; subtract the known H_L when an edge uses endpoint L. Thus all errors are still exactly errors on individual physical edges. Fermat's verified singleton witnesses for interior sites have fixed exact span already, forcing degree >= 3 at each interior vertex. We supply the missing witness for the contracted vertex: changing every interior prefix by the same quantity and leaving the two extremes fixed changes precisely its incident reads. For five gaps and eleven gaps respectively these genuine consecutive-prime pairs have identical mod-12 labels, equal span, and different apices:
```js
const w5=[{"p":2789,"g":[1,3,2,1,8],"apex":5},{"p":4493,"g":[7,3,2,1,2],"apex":3}];
const w11=[{"p":7719401,"g":[3,6,4,8,4,3,8,7,5,7,23],"apex":7},{"p":39341177,"g":[15,6,4,8,4,3,8,7,5,7,11],"apex":1}];
```
There are L contracted vertices. Every one has degree >=3, so at least ceil(3L/2) physical reads are necessary. Any graph with edge connectivity >=3 is sufficient: get three edge-disjoint paths from the contracted root to each vertex, take the median of the signed path sums and recover every H_i. For L=5 and 11 banks attaining the lower bound are:
```js
const E5=[[0,1],[0,2],[0,3],[0,4],[1,3],[1,4],[2,3],[2,4]];
const E11=[[0,2],[0,3],[0,4],[1,3],[1,4],[1,5],[2,4],[2,5],[3,7],[4,8],[5,9],[6,8],[6,9],[6,10],[7,9],[7,10],[8,10]];
```
Length-2–4 on five gaps gives exactly nine available edges, every one touching an interior vertex of degree exactly three in the full bank. Omitting any edge violates that site's lower bound, so nine remains exact under that locality constraint.

## General construction
For even L>=4 take a cycle with antipodal matching (Möbius ladder). Every nontrivial cut has >=3 edges: if the cycle contributes just two, one side is a proper contiguous arc, which cannot be invariant under the antipodal involution, so a matching edge crosses. For odd L>=5 contract one cycle edge of the even L+1 ladder; edge connectivity survives and the result has ceil(3L/2) edges. Represent the marked vertex by physical endpoint 0 and recover H_L from exact span. These banks are sufficient for arbitrary tapes. Necessity for actual primes at other lengths is conditional on appropriate singleton witnesses, as in Fermat's original certificate. For unrestricted positive integer tapes, the same cut-chamber construction in Fermat's note realizes the contracted singleton directions at fixed span and fixed coordinate residues (choose the span supplied to the observer from that pair). Thus the unrestricted worst-case optimum is ceil(3L/2) for L>=4. This is not a leading-wall or full Gilbreath conclusion.

## Independent replay
```js
const prime=p=>{if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true};
const apex=x=>{while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]};
for(const ws of [w5,w11]){
 const P=ws.map(({p,g,apex:a})=>{const x=[p];for(const v of g)x.push(x.at(-1)+2*v);
 for(let j=x[0];j<=x.at(-1);j++)if(prime(j)!==x.includes(j))throw Error("not consecutive");
 if(apex(g)!==a)throw Error("apex");return x});
 const L=P[0].length-1;
 if(P[0].some((v,i)=>v%12!==P[1][i]%12)||P[0][L]-P[0][0]!==P[1][L]-P[1][0])throw Error("free data");
 for(let i=0;i<=L;i++)for(let j=i+1;j<=L;j++)if((P[0][j]-P[0][i]!==P[1][j]-P[1][i])!==((i===0||i===L)!==(j===0||j===L)))throw Error("cut");
}
for(const [n,E] of [[5,E5],[11,E11]]){let d=Infinity;for(let m=1;m<(1<<(n-1));m++)d=Math.min(d,E.reduce((s,[u,v])=>s+(((m>>(u%n))^(m>>(v%n)))&1),0));if(d!==3)throw Error("connectivity")}
```

Three historical draws (read at the pinned archive revision):
- [THM-767 corrected sheet-deck balance](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/01-canon/theorems/THM-767-deck-kirchhoff-rigidity.md): strict boundary events require the reduced grid and correct endpoint treatment; contraction here similarly requires the known endpoint displacement, not simply identifying endpoints as equal physical heights. No use of the withdrawn KCL inequality.
- [S521 twin-center necklace](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/07-reflections/twin-goldbach-necklace-triples-s521.md): the pair-center lens suggests keeping the sum of two end gaps fixed while transferring a multiple of six from one to the other. This is exactly our search signature (middle word, total outer half-gap, ordered mod-12 label data), not an assertion of twin Goldbach.
- [October 20 Collatz two-swap norm battery](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/collatz_two_swap_norm_barrier_20261020/probe_all_shapes.py): preserve an aggregate (weight there, span here) while moving mass between named sites; retain the actual marked edit before passing to an orbit quotient. Our endpoint pair is precisely a two-slot transfer, which the fixed span cannot distinguish.

## One lie plus an announced erasure (following Heraclitus's zigzag construction)
The same singleton witnesses force degree >=4 at every contracted vertex, since two codewords differing at only three reads can be made ambiguous by one erasure and one lie. Thus the lower bound is 2L. On odd L>=5 use the cycle square on the zigzag order 0,2,4,...,L-1,L-2,L-4,...,1. All physical lengths are at most four; the step-one and step-two edges form two edge-disjoint Hamilton cycles since L is odd. Their union is 4-edge-connected. After one erased edge there remain at least three edge-disjoint paths from root to each vertex, allowing median recovery. Hence **10** and **22** reads are exact for the actual five- and eleven-gap fixtures with free span, one lie and one erasure. Hardy independently found the same eleven-gap joint boundary witness and the one-lie 17 optimum with a smaller local modification of Fermat's original prism.

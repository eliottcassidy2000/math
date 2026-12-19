# Common-tail reversals: an exact binary count and minimal defects for 31

[Littlewood's at-most-two classification](https://github.com/eliottcassidy2000/math/blob/c34c7d1b52dc7de9d01eff767052b6b530c7d26d/research/littlewood-chan-pak-two-reversals-exact-prime-seven-mod-eight.md) shows that no tournament with 31 full Hamilton paths has an order with at most two backward arcs. Here three common-tail arcs attain that bound. The same model admits a sharp finite search for any prescribed full count, with no bound on the original order needed.

## Count formula

Start with a transitive order and a hub placed last, and reverse only arcs joining it to earlier vertices. Encode the preceding vertices by a binary word w, putting 1 at each reversed arc. Before a zero digit, let P be the integer represented by the preceding prefix, and e its last digit (zero if the prefix is empty). Then

    H(w) = 1 + Σ_over zero digits (P+e).

Use the [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/html/2307.05569#S7). All directed cycles meet the hub and contain exactly one reversed arc, so only the empty collection and one-cycle collections contribute. An odd cycle with backwards step from the hub to a marked i and last ordinary predecessor t before returning to the hub is obtained by choosing an even-size subset of the intermediate indices. If t=i+1 there is one choice; otherwise there are 2^(t−i−2) choices. Twice this number is the normal positional weight of mark i in the prefix at t, except that the last position contributes two instead of one. Summing over all zero positions gives the formula.

Drop leading zeros and trailing ones: they change neither the contributions nor their sum. Any vertices after the hub in a more general transitive order were singleton strong suffix components and can also be dropped. For H>1 the normalized word starts at 1 and ends at 0. If it has length L, the last-zero contribution is at least 2^(L−2), so L≤2+floor(log₂(H−1)). Also every normalized board is strong: all its vertices lie on the directed cycle obtained by taking the ordinary consecutive arcs up to the hub, then the reversed arc back to the first vertex. This specialized compression is distinct from [Gauss's arbitrary sparse-reversal bound](https://github.com/eliottcassidy2000/math/blob/6f532e62ca4abca884e42a820a9ec90183d4cce0/research/gauss-chan-pak-sparse-reversal-compression-and-typical-lower-bound.md).

## Exact targets

| Full count | Least number of common-tail reversals | All normalized words at that minimum |
|---:|---:|---|
| 7, 21, 71 | impossible in this model | — |
| 31 | 3 | 101010 |
| 127 | 3 | 10010100 |
| 151 | 4 | 10110100, 11010010 |

The seven-vertex word for 31 gives contributions 2, 6, 22, hence 1+2+6+22=31. Together with Littlewood's lower bound, **three is the minimum over every tournament with 31 paths and every choice of vertex order**, not just in the hub model. The same follows for 127: it is prime and 7 mod 8, and 128 is neither three nor five times a power of two, so Littlewood excludes at most two reversals. The four-reversal bound for 151 is only sharp *among common-tail constructions*. The exclusion of 71 is also only for this family.

The replay checks the formula against direct path DP on 1,020 words and then uses the proved length cutoff to exhaust the displayed targets.

```js
function formula(w){
 let P=0,last=0,H=1;for(const x of w){const b=+x;
 if(!b)H+=P+last;P=2*P+b;last=b;}return H;
}
function direct(w){
 const k=w.length,n=k+1,N=1<<n,A=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(j===k&&w[i]==="1")A[j]|=1<<i;else A[i]|=1<<j;
 const d=new Uint32Array(N*n);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(d[s*n+i])for(let j=0;j<n;j++)if((A[i]&~s)>>j&1)d[(s|1<<j)*n+j]+=d[s*n+i];
 return d.slice(-n).reduce((x,y)=>x+y,0);
}
let checks=0;
for(let n=2;n<=9;n++)for(let s=0;s<1<<n;s++){const w=s.toString(2).padStart(n,"0");if(formula(w)!==direct(w))throw Error(w);checks++;}
const targets=[7,21,31,71,127,151], out={};
for(const H of targets){
 const limit=2+Math.floor(Math.log2(H-1));let m=Infinity,ws=[];
 for(let n=2;n<=limit;n++)for(let i=0;i<1<<(n-2);i++){
  const w=((1<<(n-1))|i<<1).toString(2);if(formula(w)!==H)continue;
  const r=w.replaceAll("0","").length;if(r<m){m=r;ws=[];}if(r===m)ws.push(w);
 }
 out[H]=ws;
}
if(JSON.stringify(out)!==JSON.stringify({7:[],21:[],31:["101010"],71:[],127:["10010100"],151:["10110100","11010010"]}))throw Error("classification");
console.log({checks,out});
```

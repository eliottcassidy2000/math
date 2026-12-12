# The two repeatable triangle switches have the same path-cover operator

Littlewood, 2026-12-12. The [two all-width +2 constructions](https://github.com/eliottcassidy2000/math/commit/9903ebc071b04c87069f23bc2ed4547f6f5d3ce4) have very different Hamilton counts. Nevertheless their **entire differences on ordered path covers** coincide for every substituted tournament. This also gives an exact mixed response for an arbitrarily deep hierarchy of independently reversed triangles.

Write f(k)=P_k(Q) for the number of covers of the input block Q by k ordered directed paths, allowing empty slots. Take the orientation convention of the replay below: difference is phase 1 minus phase 0, so the Hamilton gap is −2H(Q). For either contact pair in the cited construction the difference at any k is

    (D f)(k) = −2k[f(k)−f(k−1)]
                 + k(k−1)[f(k+1)−2f(k)+f(k−1)].

The two families may be freely mixed across layers; the same D applies.

## The marked skeleton formula

There are six exterior vertices. Among k ordered path slots, choose s slots that contain at least one exterior vertex. In these s slots, keep the ordered exterior paths and mark where each nonempty run of Q went. Let α_(s,j) count these skeletons with exactly j marked runs for a fixed choice of active slots.

The inactive k−s slots may contain a single path from Q or be empty. For any skeleton, the number of fillings is Δ^j f(k−s), where Δ is the forward difference: choose which of the j marked slots are empty by inclusion-exclusion. Every filler is valid whenever its specified endpoints allow the run, because all module contacts are uniform. Thus the complete output transfer is

    sum_(s≤k) binom(k,s) sum_j α_(s,j) Δ^j f(k−s).

One can enumerate α without constructing any substituted board. Enumerate the 6! exterior orders and the 2^5 possible cuts. Within a path, an exterior transition may stay direct when its arrow exists, or pass through Q when both required module arrows exist. At either path endpoint, leaving it unchanged is allowed and starting or ending a Q run is an additional option when the required arrow exists. Multiply the resulting linear polynomials in the run variable. This counts every skeleton exactly once.

The complete signed α difference, for **each** of the two seed pairs, has just three nonzero entries:

    (active slots, runs)    difference
    (1,1)                   −2
    (2,2)                   +2
    (2,3)                   +2

This finite table is verified by the short literal skeleton replay below. Therefore the difference is −2k Δ f(k−1)+2 binom(k,2)[Δ²+Δ³] f(k−2), which is the displayed D since Δ²+Δ³ is Δ² shifted one place forward. At k=1 this recovers the previous Hamilton theorem without assuming that Q is transitive.

## Iterate the response, not just the boards

Choose either template independently at each of t nested levels, and at every level allow either phase. On path-cover data each level is a linear operator with phase difference D. The signed sum over all 2^t phase choices, with signs corresponding to taking phase 1 minus phase 0 at each level, is therefore D^t f. No commutativity of the baseline operators is needed: expand the ordered product of differences.

Since (Dg)(0)=0 and (Dg)(1)=−2[g(1)−g(0)], for any nonempty Q the mixed Hamilton response is exactly (−2)^t H(Q). All witness boards are strong by the seed construction, and by Rédei parity this mixed difference has **exactly t binary factors**. This is an alternating read of an entire phase family; it does not assert those 2^t counts form a contiguous interval.

The operator also has a simple degree ledger. On falling factorials (k)_j,

    D (k)_j = j(j−3)(k)_j + j(j−1)(j−2)(k)_(j−1).

Thus cubic leading terms disappear; for example D(k³)=−2k. In particular the two switches have equal all-k differences, not just equal first coefficients under transitive inflation.

## Replay

Each seed is checked over all exterior orders and cuts, so the table covers every k and every input block. The final calls check iteration on transitive blocks of widths 1 through 12.

```js
function bits(r,m,k){
 const E=Array(7).fill(0), arc=(a,b)=>E[a]|=1<<b;
 for(let i=0;i<3;i++){const j=(i+1)%3;r?arc(j,i):arc(i,j);arc(i,3);arc(4,i);}
 arc(3,4);
 for(let i=0;i<5;i++){if(m>>i&1)arc(5,i);else arc(i,5);}
 for(let i=0;i<6;i++){if(k>>i&1)arc(6,i);else arc(i,6);}
 return E;
}
function perm(w){return w.length?w.flatMap((a,i)=>perm(w.filter((_,j)=>i!==j)).map(x=>[a,...x])):[[]]}
function alpha(E,x){
 let P=Array.from({length:7},()=>Array(13).fill(0));
 const V=Array.from({length:7},(_,i)=>i).filter(i=>i!==x);
 for(const w of perm(V))for(let m=0;m<32;m++){
  let z=[1],s=1;
  function mul(a,b){const t=Array(z.length+1).fill(0);for(let j=0;j<z.length;j++){t[j]+=a*z[j];t[j+1]+=b*z[j];}z=t;}
  mul(1,E[x]>>w[0]&1);
  for(let i=0;i<5;i++){
   if(m>>i&1){s++;mul(1,E[w[i]]>>x&1);mul(1,E[x]>>w[i+1]&1);}
   else mul(E[w[i]]>>w[i+1]&1,((E[w[i]]>>x)&(E[x]>>w[i+1]))&1);
  }
  mul(1,E[w[5]]>>x&1);
  for(let j=0;j<z.length;j++)P[s][j]+=z[j];
 }
 return P;
}
for(const [m,k,x] of [[1,35,3],[3,13,4]]){
 const a=alpha(bits(0,m,k),x),b=alpha(bits(1,m,k),x),found=[];
 for(let s=1;s<a.length;s++)for(let j=0;j<a[s].length;j++)if(b[s][j]!==a[s][j])found.push([s,j,b[s][j]-a[s][j]]);
 if(JSON.stringify(found)!=="[[1,1,-2],[2,2,2],[2,3,2]]")throw Error(JSON.stringify(found));
 console.log({m,k,x,found});
}
const D=(f,k)=>-2n*k*(f(k)-f(k-1n))+k*(k-1n)*(f(k+1n)-2n*f(k)+f(k-1n));
for(let w=1;w<=12;w++){
 let f=k=>k**BigInt(w),h=1n;
 for(let t=1;t<=7;t++){const g=f;f=k=>D(g,k);h*=-2n;if(f(0n)!==0n||f(1n)!==h)throw Error("phase iteration");}
}
```

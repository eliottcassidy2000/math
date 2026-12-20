# The row-129 endpoint ramp persists to the full apex

At the actual fixed left ancestry ending at prime 80,420,117, the [sharp prime-endpoint ambiguity](https://github.com/eliottcassidy2000/abstract-structures/blob/1646473f033f5a1b951a741572ed58eb681e9b9a/abstract-concepts/gilbreath-row129-exact-online-16777216.md) is 76 versus 78 in the last half-gap. [Weil's whole row-129 even fiber](https://github.com/eliottcassidy2000/math/blob/52a1f0a08654d2ac02bbea979dff7287e3ddb2e4/research/weil-gilbreath-row129-entire-terminal-parity-fiber.md) reaches 78; the [row-8,192 ramp](https://github.com/eliottcassidy2000/abstract-structures/blob/5a1100fc54b2727545b5d11363546c4140b10f70/abstract-concepts/gilbreath-row8192-parity-ramp-and-brier-affine-lifts.md) reaches 4,070 on even inputs. The same exact formula holds **at every depth 16 through the full apex 4,692,520**. Its apex ramp parameter is **2,346,777**, so every positive even half-gap through **2,346,778** gives 1 at the apex; the next one gives 3. These alternative endpoints are synthetic and earlier gaps are fixed, not re-inferred from coarse data.

Let `a_i` be the fixed left part's rightmost cell at depth i and `s_d=sum(a_i,0<=i<d)`. For every nonnegative integer final half-gap x:
```
F_d(x) = max((x - s_d) mod 2, x - s_d),     16 <= d <= 4692520,
```
where mod 2 is 0 or 1. Threshold samples:
```
d          16  128  129  174  238  500  760  1024  4096   65536   1048576  4692520
s_d        21   76   77  108  141  270  394   516  2034   32749    524265  2346777
```
The 142 even half-gap threshold already holds at row 238. At row 129, odd inputs through 77 give 0 and even inputs through 78 give 1.

## Proof and the fast continuation

Appending x changes only the right boundary; recursively it applies the maps `x -> |x-a_i|` in order. Above `s_d` every fold stays on its positive branch, so the result is exactly `x-s_d`. At d=16 check the remaining 22 inputs x=0,…,21 directly. The finite collar gives a_i∈{0,1} for 16≤i<174. In the same exact sieve, the entire actual left row 174 is binary. Binary absolute difference is XOR, so a_i∈{0,1} for the rest of the left triangle. The operation with a_i=0 leaves the clipped parity ramp unchanged. With a_i=1 the new argument is `x-s_d-1`: above the clipping threshold this is ordinary subtraction, and below it the two parity bits interchange. Induction proves the all-depth formula.

To compute all remaining parameters, reverse the actual row-174 word, calling it b[j]. The i-th right boundary entry from this row onward is `xor_{j subsetbit i} b[j]`, by Pascal parity. The subset-zeta transform computes the whole diagonal in O(N log N) binary operations after the first 174 integer folds. Truncation at a non-power-of-two is exact since every submask of i is at most i. That avoids a quadratic replay on more than four million rows.

```js
const p0=80420117,D=174,M=p0,S=new Uint8Array((M>>1)+1);S[0]=1;
for(let p=3;p*p<=M;p+=2)if(!S[p>>1])
  for(let n=p*p;n<=M;n+=2*p)S[n>>1]=1;
let g=new Uint8Array(4800000),N=0,last=3;
for(let p=5;p<=M;p+=2)if(!S[p>>1]){
 let h=(p-last)/2;if(h>255)throw Error(h);g[N++]=h;last=p;
}
if(N!==4692520||last!==p0)throw Error("endpoint");
let L=[],q=N;
for(let d=0;d<D;d++){
 L.push(g[q-1]);for(let i=0;i<q-1;i++)g[i]=Math.abs(g[i]-g[i+1]);q--;
}
if(L.slice(16).some(x=>x>1)||g.subarray(0,q).some(x=>x>1))throw Error("binary left side");
const head=L.slice(0,16),sum=head.reduce((a,b)=>a+b,0);
if(sum!==21)throw Error("head");
for(let x=0;x<=sum;x++)
 if(head.reduce((u,v)=>Math.abs(u-v),x)!==((x-sum)&1))throw Error("ramp base");
let a=g.subarray(0,q);a.reverse();
for(let k=1;k<q;k*=2)for(let j=k;j<q;j+=k*2)
 for(let i=j;i<Math.min(j+k,q);i++)a[i]^=a[i-k];
let total=0,C={},targets=new Set([16,128,129,174,238,500,760,1024,4096,65536,1048576,N]);
for(let i=0;i<N;i++){
 total+=i<D?L[i]:a[i-D];if(targets.has(i+1))C[i+1]=total;
}
if(Object.values(C).join()!=="21,76,77,108,141,270,394,516,2034,32749,524265,2346777")
 throw Error(JSON.stringify(C));
```

The formula turns a last-gap robustness question into an exact cumulative count of binary left-neighbor cells. It does not bound the waiting time uniformly over prime ancestry, nor does it apply to arbitrary interior edits that fan out along overlapping paths. Even at depth two, the middle input of `(0,x,6)` sends x=0,2 to 6,2, skipping the same-parity value 4. The one-path topology at the edge is an essential hypothesis.

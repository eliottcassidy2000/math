# The sparse K4 bank spans the entire cubic endpoint space

For each four-vertex labeled tournament, let x be its six orientation bits. A border probe reads the Boolean function (H−1)/2 mod 2, where H is the number of Hamilton paths. In the [193-mask sparse strong bank](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md), the linear span of all response columns has dimension **28**, and its least nonzero weight is **12**. This is the space of XOR combinations of physical reports, not an assertion that an arbitrary such column is one physical probe. In particular it does not settle the shorter fixed-bank erasure problem.

## Why precisely these directions

As an integer multilinear function of the six orientation bits, H is a weighted sum of path indicators. Each path uses at most three edges with both endpoints in the core, so the degree is at most three. Rédei's oddness theorem says H is odd on every input; Boolean Möbius inversion therefore makes every nonconstant coefficient of H even. The normalized Boolean report has the same degree bound.

At cubic degree the selected undirected arcs must be a spanning path through the core, traversed as one block within the full Hamilton path. Its two traversals have opposite product signs since there are three core edges. The outside arrangements depend only on the ordered endpoints of this block. Thus the integer coefficient of H is, up to the orientation sign, the difference of two endpoint attachment counts. After division by two and reduction mod 2 the sign vanishes. In particular the two undirected length-three paths with the same unordered endpoints have the same Boolean cubic coefficient. This is the K4 specialization of the [endpoint-register theorem](https://github.com/eliottcassidy2000/math/blob/f9446c37b6d819d492f70f6ad6efd6d9d466feda/research/hadamard-chan-pak-top-mod4-endpoint-register.md).

The resulting space has 22 freely variable coefficients of degree at most two and six endpoint cubic directions. The sparse physical bank actually fills all 28 dimensions: Gaussian elimination on the literal 64-bit response columns finds the following basis, given in the cross-mask notation of Euler's generator:
```
0, 72, 128, 136, 192, 200, 1024, 1032, 1088, 1096, 1152, 1160, 1216, 2048, 2056, 2112, 2120, 2184, 2248, 3200, 3208, 3272, 16, 80, 88, 1040, 1104, 264
```
So even allowing arbitrary fixed outside tournaments cannot add any new *linear direction* for this K4 observable, though it can add different legal individual measurements.

## Exact weight enumerator

Split the 28-dimensional space into the 64 cosets of its quadratic subspace. The zero cubic coset is the usual degree-at-most-two Boolean space. **Every one of the 63 nonzero cubic endpoint cosets has the same weight enumerator.** Each has 32 functions of weight 12, 384 of weight 16, 17,312 of weight 20, 230,912 of weight 24, 1,010,752 of weight 28, and 1,675,520 of weight 32, with reflected counts at weights 36 through 52 by adding the constant 1. Thus the full probe space has exactly **2,016** weight-12 functions, and no weight-8 functions although degree three by itself would allow them. Its full spectrum is:
```
weight      0    12     16       20        24        28         32
count       1  2016  26796  1090656  14839104  64566208  107385894
```
Reflect the entries below 32 across weight 32 for the higher weights.

This is a finite integer census, not a claim of an affine symmetry between all 63 endpoint directions. The replay reduces them to eleven graphs on the four endpoint labels up to relabeling (including the zero graph). Relabeling the tournament acts by permuting the six variables and sometimes replacing a variable by its complement; it preserves weights and the quadratic subspace. Each representative then needs only 2^22 Gray-code XOR steps.

## Replay

First, use Euler's bank generator (it provides A). The basis check is:
```js
const B=new Map();let q=[];
for(const [k,h] of A){
 let z=h;
 while(z){const i=z.toString(2).length-1;
  if(!B.has(i)){B.set(i,z);q.push(k);break;}
  z^=B.get(i);
 }
}
if(q.length!==28)throw Error(q);
```
For the enumerator, generate the input with Python; the first line is the 22 quadratic basis functions, and each later line gives one endpoint graph, its orbit size, and its cubic representative as a 64-bit truth table.
```python
import itertools
edges=list(itertools.combinations(range(4),2))
paths={}
for p in itertools.permutations(range(4)):
    v=sum(1<<edges.index(tuple(sorted(z))) for z in zip(p,p[1:]))
    j=edges.index(tuple(sorted([p[0],p[-1]])))
    paths.setdefault(j,set()).add(v)
f=lambda v:sum(1<<x for x in range(64) if x&v==v)
print(*(f(v) for v in range(64) if v.bit_count()<=2))
top=[f(min(paths[i]))^f(max(paths[i])) for i in range(6)]
for b in range(64):
    orbit={sum(1<<edges.index(tuple(sorted([p[x],p[y]])))
               for i,(x,y) in enumerate(edges) if b>>i&1)
           for p in itertools.permutations(range(4))}
    if b!=min(orbit): continue
    x=0
    for j,v in enumerate(top):
        if b>>j&1:x^=v
    print(b,len(orbit),x)
```
Feed that to this C++ counter, which checks the equality of nonzero cubic coset enumerators.
```cpp
#include <bits/stdc++.h>
using namespace std;
int main(){
 uint64_t rows[22];for(auto &x:rows)cin>>x;
 int b,c;uint64_t v;uint64_t full[65]={};vector<int> cubic;
 while(cin>>b>>c>>v){
  vector<int> h(65);h[__builtin_popcountll(v)]++;
  for(unsigned i=1;i<(1u<<22);i++){
   v^=rows[__builtin_ctz(i)];h[__builtin_popcountll(v)]++;
  }
  if(b){if(cubic.empty())cubic=h;else assert(cubic==h);}
  for(int i=0;i<=64;i++)full[i]+=(uint64_t)h[i]*c;
 }
 assert(full[12]==2016 && !full[8]);
 for(int i=0;i<=64;i++)if(full[i])cout<<i<<':'<<full[i]<<'\n';
}
```

# Exact multiband rank for the prime-2 carry register

The [two-band graph calculation](https://github.com/eliottcassidy2000/math/blob/9be703a462fd3a441e60899e0ade55764c436608/research/gilbreath-prime2-phase-register-two-band-graph-rank.md) handles two adjacent offsets s−d. Partitioning a longer list into such pieces can pay too much for high ranks shared across the cuts. A sliding elimination computes the exact **uncropped** rank at any finite offset spread W, in O(m(W+3)^2) binary operations and O((W+3)^2) active storage for m visited cells. The costs do not depend on the absolute origin or on how many intervening indices have no mark.

## Common change of variable and local elimination

Set u=max(s−d), W=u−min(s−d), and y=1+x. In a bank at cell (s,d), scale all its available generator rows X,Y,X+Y by the same factor x^(u+1), with X=x^(d−s)(1+x)^s and Y=x^(-1)X. The transformed rows are
```
y^s(1+y)^(u+1−(s−d)),
y^s(1+y)^(u−(s−d)),
y^{s+1}(1+y)^(u−(s−d)).
```
Every row lies in exponents [s,s+W+1], including when the unscaled variables included a Laurent factor. This is one common injective map before projection, not a separate gauge per cell. Lucas gives each coefficient by a subset test. Any common origin shift can be dropped.

Process cells in increasing s (the physical ordering has s nondecreasing), using the *lowest* nonzero degree for a pivot. Before starting the next cell, retire pivots below its s. A row beginning at or above s cannot need them: reducing by a retained pivot never introduces a degree below that pivot. Each retained pivot, formed at some earlier s'≤s, has upper degree ≤s'+W+1≤s+W+1, inductively. Therefore no XOR widens the active window. Successful pivots count the exact rank. For a witness of independence, output the successful row labels while running; keeping a full dependency vector is not required for the stated storage bound. Run once per selector bank with that bank's retained phase marks. Cropping later can only lower rank; this does not compute the cropped rank or assert independence of the low factors.

## A four-cell strict example

Take Q=4 and raw pairs (E,c)=(0,1),(4,3),(8,4),(12,6). Their increments admit unit-step interpolation with 0≤Δc≤ΔE. They give (s,d)=(0,0),(0,1),(1,2),(1,3). Keep X, X, {X,Y}, {X,Y} respectively. In common polynomial coordinates with u=0, multiply the whole list by one more x for display:
```
1+y²;   1+y+y²+y³;   {y+y²+y³+y⁴, y+y³};
{y+y⁵, y+y²+y³+y⁴}.
```
The sum of the first two is Y of the third cell, and X of the third equals Y of the fourth. Four distinct degrees supply four independent rows, so the exact rank is four. Every partition into consecutive stretches of offset spread ≤1 costs at least five: the first relation crosses the first possible cut, and the duplicate crosses the last; the middle cut separates both. This is a physically interpolable address list with prescribed phase marks, not a demonstration that the marks occur on some prime route.

The difference can grow without bound: repeat translated copies, decreasing the absolute offset by two between copies (holding c still for the two-band depth gain) and moving the shared origin forward by more than the total spread plus two between marked copies. For any finite number r of copies, such gaps can be chosen in advance. The common polynomial register then gives disjoint exponent windows for the copies, so ranks add, while any width-one partition still pays at least five per copy. Intermediate physical steps can be unmarked. This does not add any prime representability assumption.

## Replay

The verifier below uses x^(u+2) as a common scale instead of x^(u+1); that adds one to the width bound in the code but not to rank. It compares the sliding algorithm to full elimination on 16,000 interpolated random fixtures, then finds the stated four-cell example. Its short integer masks are for these fixtures; wider implementations use bit arrays or BigInt windows.

```js
const result=(()=>{
function poly(w){let q=0;for(let i=w;;i=(i-1)&w){q^=1<<i;if(!i)return q;}}
function fs(s,d,u,k){const w=1+u-(s-d);const p=poly(w);return k===0?poly(w+1):k===1?p:(p^poly(w+1));}
function rank(cells){const u=Math.max(...cells.map(([s,d])=>s-d)), p=new Map();let rank=0;
 for(const [s,d,mask] of cells){for(const t of p.keys())if(t<s)p.delete(t);
 for(let i=0;i<3;i++)if(mask>>i&1){let v=fs(s,d,u,i);while(v){const low=31-Math.clz32(v&-v),key=s+low;if(!p.has(key)){p.set(key,v>>>low);rank++;break;}v^=p.get(key)<<low;}}}return rank;}
function split(c){const v=[0];for(let j=1;j<=c.length;j++){
 let lo=Infinity,hi=-Infinity,best=Infinity;
 for(let i=j-1;i>=0;i--){lo=Math.min(lo,c[i][0]-c[i][1]);hi=Math.max(hi,c[i][0]-c[i][1]);if(hi-lo>1)break;best=Math.min(best,v[i]+rank(c.slice(i,j)));}v.push(best);}return v.at(-1);}
function brute(cells){const u=Math.max(...cells.map(([s,d])=>s-d)),p=new Map;let r=0;for(const [s,d,m] of cells)for(let i=0;i<3;i++)if(m>>i&1){let v=BigInt(fs(s,d,u,i))<<BigInt(s);while(v){let k=v.toString(2).length;if(!p.has(k)){p.set(k,v);r++;break;}v^=p.get(k);}}return r;}
let seed=77;function rng(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>16)%n;}
let checks=0,best=null;
for(let l=0;l<16000;l++){
 let Q=4,E=rng(4),C=rng(4),cells=[],raw=[];
 for(let k=0;k<16;k++){let s=Math.floor(C/Q),d=Math.floor(E/Q);if(!cells.length||s!==cells.at(-1)[0]||d!==cells.at(-1)[1]){cells.push([s,d,1+rng(7)]);raw.push([E,C]);} E++;C+=rng(2);}
 const r=rank(cells),b=brute(cells);if(r!==b)throw [cells,r,b];checks++;
 const p=split(cells);if(p>r&&(!best||cells.length<best.cells.length|| (cells.length===best.cells.length&&p-r>best.split-best.rank)))best={cells,raw,r,rank:r,split:p};
}
return {checks,best};
})();
if(result.checks!==16000||result.best.rank!==4||result.best.split!==5)throw Error("replay");
console.log(result);
```

The [rooted tournament cut code](https://github.com/eliottcassidy2000/math/blob/4a4913a5531c24b8aa9029a97034142a98e39cfb/05-knowledge/results/kaczynski_rooted_fourth_trace_cut_code_20261212.md) gives the two-band incidence analogy; [arithmetic tensor endpoint contraction](https://github.com/eliottcassidy2000/math/blob/3ae6f4a8303777d90882337a54754ae3a591cfdc/research/lonely-runner-p31-kleene-and-integer-tensor-endpoint-orbit.md) motivates keeping the shared endpoint; [weighted Pascal suffix recursion](https://github.com/eliottcassidy2000/math/blob/6bf79d0506e8a8086d15c32da1e54e06acf29e72/research/fermat-gilbreath-exact-pascal-suffix-weight-dyadic-recursion.md) motivates computing the compatible joint state before pricing local pieces. The leading Gilbreath conjecture is not settled.

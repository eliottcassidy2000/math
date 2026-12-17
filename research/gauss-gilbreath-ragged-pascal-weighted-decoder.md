# Ragged Pascal gaps: exact weighted ambiguity and decoding

Hardy’s [ragged remainder rank](https://github.com/eliottcassidy2000/math/blob/fd7b43f2582940a32c0a3f4a4a9aeeab7848b498/research/hardy-gilbreath-near-dyadic-ragged-gap-pascal-rank.md) counts completions. We determine how close two completions can be, with arbitrary nonnegative site costs, and how to find a cheapest completion of any measured syndrome. Scope: this is a trusted-output parity calculation for the same near-dyadic regime, not an estimate on actual primes or the integer Gilbreath wall.

Let s be the remainder length and E the physical addresses missing. The observable remainder is Σ_(j∈E) u_j(1+x)^j mod x^s. A distinct completion costs the sum of costs of its changed sites. Write d_s(E,c) for the minimum nonzero kernel cost, infinity if none.

## Weighted ambiguity recursion

* For s=0, the minimum is the cheapest input (or infinity for empty E).
* For s>0 fold positions modulo the least dyadic L≥s. Let m_r be the cheapest cost in residue r. Let b be the minimum sum of the two cheapest costs in any one residue (infinity without a duplicate). If s=L, return b.
* Otherwise put H=L/2. Keep only lower addresses i with both i and i+H occupied, assign new cost m_i+m_(i+H), and call the same algorithm at length s−H on those weighted addresses. Return the minimum of b and that result.

Proof: the fold uses the parity of each class. If all its parities are zero, any nonzero original word uses at least two sites of a single class, and a cheapest pair attains the bound. Otherwise any odd class can be represented by its cheapest site. A residue word is in the kernel exactly when all low-half Pascal coefficients vanish and the truncated high half vanishes. In degree <H the Pascal columns form a basis, so the two class parities at i and i+H must agree, and an unpaired class must vanish. Each chosen pair contributes to the high remainder precisely the i-th shorter Pascal column. Hence all other candidate minima are exactly the recursively priced ones. The triangle compiler can score a prescribed count, but cannot reconstruct this distance from the scalar rank.

With unit costs, every nontrivial minimum distance is a **power of two**: the first branch collision costs 2 and each pending forced pair doubles. More explicitly, the distance is 2^(k+1) when the first same-residue collision occurs after k pair steps; if no collision occurs and the rank is full it is infinity. At s=6 the sets {0,2,4,6} and {0,2,4,8} each have four unknown sites and rank three. The first ambiguity changes all four sites; the second changes only 0 and 8. A trusted register plus its raw gap guesses therefore corrects one wrong input in the first case and not in the second. This says nothing about errors in the output syndrome.

## Full affine decoder and weight enumerator

The same recursion works with a nonzero measured remainder b(x). Give each physical site its two costs c(0),c(1), both nonnegative. In each residue fold, retain the cheapest assignment of each parity by a two-state XOR convolution. Obtain `h_i`, the required XOR of lower/upper class parities, by expanding the low part of b in the full Pascal basis at length H. If neither class exists it must be 0. If just one exists it is forced to h_i. If both exist, let v_i be the upper parity; the lower parity is h_i XOR v_i. Transfer the combined cost tables
```
C_i(v)=C_lower(h_i XOR v)+C_upper(v)
```
to the shorter remainder. Subtract the forced single upper columns from its target. For s=L, expand the syndrome in its full Pascal basis and use the forced parity costs directly. For s=0 all remaining parity choices are unconstrained. The recursion strictly shortens; an attaining assignment is recovered by backtracking the named classes. Replace min/+ with sum/product, associating a site of cost c with a monomial z^c, and obtain the full cost enumerator by the very same algorithm for integral costs. This works for asymmetric soft reports as well as unweighted ambiguity; dynamic weights do not change the Pascal geometry.

Cross-links: [ragged wild-jet carry atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/1092506b95a83b60b38307c8ab2b766406ea476a) also keeps named branch positions; [Euclid’s full-width rank](https://github.com/eliottcassidy2000/math/blob/839cd5dd7bef97cc219ddfe700ee922925f8ecc6/research/gilbreath-three-window-rank-all-widths-complementary-dyadic-cap.md) is for solid windows. Three lateral archive draws: [the binary clock’s Reed–Muller envelope](https://github.com/eliottcassidy2000/math/commit/612aaa7229e3c8151315fe6271ad6f8c4b1482a9), [Pell-filtered near-twin tournament rewiring](https://github.com/eliottcassidy2000/math/commit/c076ca3d0ea2dabacd339a008e509d9f294d3323), and [two-anchor Collatz friezes](https://github.com/eliottcassidy2000/math/commit/2ba93dab07b14a9a816914ff86a5a73d298ff29f). These distinguish a code's dimension, a least feasible change, and the extension information lost by a trace. The separate [nonabelian Latin-sheet counterexample](https://github.com/eliottcassidy2000/math/commit/7ae56c61cfc729c23f46d8ebd724d43b2a7fac88) tests a different forgotten structure; this binary decoder requires additivity.

## Replay
Weighted recursion versus complete kernel-word enumeration over 3110 address/cost patterns, including duplicates at physically distinct addresses.
```js
function replay(){
const up=s=>{let L=1;while(L<s)L*=2;return L;};
function f(s,E){
 if(!E.length)return Infinity;
 if(!s)return Math.min(...E.map(([,w])=>w));
 const L=up(s), G=new Map();
 for(const [j,w] of E){const r=j%L,a=G.get(r)||[];a.push(w);G.set(r,a);}
 let d=Infinity;
 for(const a of G.values()){a.sort((x,y)=>x-y);if(a.length>1)d=Math.min(d,a[0]+a[1]);}
 if(s===L)return d;
 const H=L/2,T=[];
 for(let i=0;i<H;i++)if(G.has(i)&&G.has(i+H))T.push([i,G.get(i)[0]+G.get(i+H)[0]]);
 return Math.min(d,f(s-H,T));
}
function col(s,j){let b=0;for(let i=0;i<s;i++)if((i&j)===i)b|=1<<i;return b;}
function brute(s,E){let d=Infinity;
 for(let b=1;b<2**E.length;b++){let t=0,w=0;for(let i=0;i<E.length;i++)if((b>>i)&1){t^=col(s,E[i][0]);w+=E[i][1];}if(!t)d=Math.min(d,w);}
 return d;
}
let count=0;
for(let s=1;s<=8;s++)for(let b=0;b<2**up(s);b++){
 const E=Array.from({length:up(s)},(_,j)=>[j,1+(j*17+b)%11]).filter(([j])=>(b>>j)&1);
 if(f(s,E)!==brute(s,E))throw Error([s,b]); count++;
}
let k=92;const rand=()=>k=(Math.imul(k,1664525)+1013904223)>>>0;
for(let a=0;a<2048;a++){
 const s=1+(rand()>>>12)%11; const E=[];
 for(let j=0;j<24&&E.length<11;j++)if((rand()>>>17)%3===0)E.push([j,1+(rand()>>>10)%27]);
 if(f(s,E)!==brute(s,E))throw Error([s,E]);count++;
}
return count;
}
console.log(replay());
```

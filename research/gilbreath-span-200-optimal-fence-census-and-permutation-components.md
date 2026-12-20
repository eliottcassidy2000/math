# All 61 minimum-modulus fences and their repair geometry

For the protected offsets `0,14,32,56,84,114,144,146,176,182,200`, the [global modulus optimum](https://github.com/eliottcassidy2000/math/blob/5c71a58c6a61507f296781cb53ea3a05b8b3cee4/research/gilbreath-span-200-global-minimum-fence-modulus.md) is 71#. At that modulus there are **exactly 61** starting classes. The least nonnegative representative is **1125276790008969731754077**, obtained from [Euler's original fence](https://github.com/eliottcassidy2000/math/blob/caeec81b03fe5eae27fd1fb43f1e2a06c49c20e6/research/euler-gilbreath-span-200-smaller-composite-fence.md) by the already identified simultaneous change `47→9, 53→40`. This minimizes the CRT representative at the optimum modulus only; it does not certify any prime block.

The complete graph of moves changing at most two starting residues has seven components:

| vertices | edges | marked structure |
|---:|---:|---|
| 1 | 0 | isolated |
| 10 | 12 | eight vertices of degree 2, two of degree 4 |
| 18 | 45 | restricted four-slot permutation bank; contains Euler's fence and the least start |
| 24 | 72 | full four-slot permutation bank |
| 4 | 4 | square |
| 3 | 2 | path |
| 1 | 0 | isolated |

No fence permits a one-prime change. Allowing changes at up to 12 primes still leaves one fence isolated from the other 60; allowing 13 connects all 61. These classifications are on distinct CRT classes, not choices of witnesses for a covered offset.

## Why the two largest components are permutation banks

Freeze all but the named four primes in each chart. In both cases the still-uncovered offsets are the same four marks, **66, 86, 90, 132**. Their span is 66. For the moving primes, none divides a difference of two marks (differences: 4,20,24,42,46,66); a row therefore hits at most one mark. All four primes have to choose a different mark. For residue column of prime p, choosing mark t means the unique starting residue `-t mod p`.

- On **41,53,61,71**, every entry is allowed. The 24 choices are the bijections between four prime labels and four offset labels. Two-prime moves are transpositions, giving six moves at each fence.
- On **47,53,67,71**, all entries except **67→66** are allowed: 66 coincides mod 67 with protected offset 200. Thus there are 24−6=18 choices, each with five allowed transpositions. The missing move in [Euler's original K4](https://github.com/eliottcassidy2000/math/blob/6c6a51e749f09e43d749e5c21ad1618c99d78b6d/research/euler-gilbreath-span200-minimum-fence-reconfiguration.md) is {47,67} because 47 carries 66 in that particular fence. The omitted edge moves as the named 66 moves; it is not a fixed missing pair.

This is a literal use of the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the aggregate cost (modulus) stays fixed, the local compatibility is a forbidden entry in a named matching, and a length-four alternating cycle gives a two-column repair. The same mark set supports the restricted and full permutation patterns despite the distinct prime sets.

## Exact replay

At each prime branch over every residue that misses the protected offsets, **including** rows covering no as-yet-uncovered offset. The sum of remaining row capacities bounds the total number of newly covered positions; a surviving position with no admissible remaining row is also impossible. Neither test forbids overlap, and each full residue vector has one search history. CRT then gives an exact bijection with starting classes.

```js
const V=[0,14,32,56,84,114,144,146,176,182,200];
const U=Array.from({length:201},(_,i)=>i).filter(i=>!V.includes(i));
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71];
const R=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>V.every(x=>(x+r)%p)));
const M=P.reduce((m,p)=>m*BigInt(p),1n);
const W=P.map(p=>{let a=M/BigInt(p),b=1n;while(a*b%BigInt(p)!==1n)b++;return a*b;});
const A=[], N=Array(21).fill(0), Q=Array(21).fill(0);
function walk(i,u,seq){
  ++N[i];
  if(i===P.length){if(!u.length)A.push(seq);return;}
  let cap=0;
  for(let j=i;j<P.length;j++){
    const p=P[j], c=new Uint8Array(p);
    for(let t of u)c[(p-t%p)%p]++;
    let m=0;for(let r of R[j])m=Math.max(m,c[r]);cap+=m;
  }
  if(cap<u.length)return;
  if(u.some(t=>!P.slice(i).some((p,k)=>R[i+k].includes((p-t%p)%p))))return;
  ++Q[i];
  for(let r of R[i])walk(i+1,u.filter(t=>(t+r)%P[i]),[...seq,r]);
}
walk(0,U,[]);
if(A.length!==61||Q.join()!=="1,1,1,1,2,6,30,179,901,2433,6454,12429,14224,9754,5150,2373,1084,689,56,61,0")throw Error("count");
const X=A.map(a=>a.reduce((s,r,i)=>s+BigInt(r)*W[i],0n)%M);
if(X.reduce((a,b)=>a<b?a:b)!==1125276790008969731754077n)throw Error("CRT minimum");
const D=A.map(a=>A.map(b=>a.filter((r,k)=>r!==b[k]).length));
function components(r){
 const S=new Set(A.keys()), C=[];
 while(S.size){const q=[S.values().next().value];S.delete(q[0]);
   for(let a of q)for(let b of S)if(D[a][b]<=r){S.delete(b);q.push(b);}
   C.push(q);
 }return C;
}
if(components(1).length!==61||components(2).map(c=>c.length).join()!=="1,10,18,24,4,3,1"
 ||components(12).map(c=>c.length).sort((a,b)=>a-b).join()!=="1,60"||components(13).length!==1)
 throw Error("reconfiguration");
console.log(A.length,components(2).map(c=>[c.length,c.flatMap(a=>c.filter(b=>a<b&&D[a][b]===2)).length]));
```

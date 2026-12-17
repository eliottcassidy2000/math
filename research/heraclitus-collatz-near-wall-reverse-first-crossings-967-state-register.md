# Exact lengths and competing short reverse witnesses in a ten-bit register

This refines the [942-state Boolean register](https://github.com/eliottcassidy2000/abstract-structures/blob/c94ebad3e78b392217f884aadb527c94116dce91/research/collatz-near-wall-boolean-short-reverse-minimal-942-state-filter.md) and uses the same [short inverse table and height band](https://github.com/eliottcassidy2000/math/blob/b1a5b462b3e101831f4e6f45ea4c896444c6f104/research/collatz-twenty-odd-full-marked-pell-reflection-and-near-wall-fresh-sieve.md): positive seed n≥32768, named landing n≤w≤33n/32, and an incoming edge whose owner is retained. The online register computes only the arithmetic component. No claim is made that its outputs are realized within the height band after every possible input suffix.

For a fresh inverse branch, stop at the first source below n, or after twelve steps. If the incoming edge was even, the result is either nothing or the one-step odd inverse: a fresh first edge, if it exists, already crosses. If it was odd, an admissible branch starts EE. Exactly four classes of w modulo 2187 then have **two** distinct prefix-minimal witnesses, always of different lengths:

| w mod 2187 | Shorter | Longer |
|---:|---|---|
| 410 | EEOEOOOOO | EEEEOOOOOOO |
| 1316 | EEOOOO | EEOOOEEOOOO |
| 1982 | EEOOEOOOO | EEOEEOOOOOO |
| 2153 | EEOOOEOOO | EEOOEEOOOOO |

No class has three. The longer word in each row is not an extension of the shorter one. This is competition **within** the same incoming-edge mark and landing residue, not a collision between two unrelated copies of the board.

| Output per time | Exact minimum states | Longest distinguishing horizon |
|---|---:|---:|
| Whether any witness exists | 942 | 154 |
| Shortest qualifying length (or none) | 963 | 154 |
| Number of first-crossing witnesses | 946 | 90 |
| Exact list of all first-crossing words | 967 | 90 |

All four fit in ten bits. In particular, preserving the actual reverse words does not cost an additional bit compared to the Boolean detector, even though it enlarges the state space. The two-branch residues are conditional arithmetic addresses, not trajectory probabilities.

## Proof and exact replay

A prefix with affine map (a·w+c)/d has slope a/d. The heights from the cited near-wall table apply to every compatible prefix of a fresh branch: when it starts EE and has length at most 12, its value crosses below n exactly for a<d. At the first crossing no more than seven odd inverses can have occurred: reaching an eighth by step 12 would have passed through a seventh at step at most 11, already giving a/d≤2048/2187<1. Thus terminal d divides 2187. For a proposed terminal word, divisibility by d implies the preceding inverse operations were integral too: a doubling cannot remove a power of 3 from the denominator, and for an odd step the new numerator 2z−d can be divisible by d only if the old numerator z was. Both branches retain positivity in the inherited window. This enumerates without sampling w and automatically counts only the first crossing of each path.

Use a deterministic Moore output register, not a Moore graph. Its detailed states are (w mod 2187, incoming parity). For incoming odd only residues w≡2 mod 3 occur. Each such detailed state is physically realizable by taking a positive predecessor of the recorded parity. Any specified finite future parity word fixes just a dyadic class of w and can be imposed jointly with that odd residue by CRT. As in the Boolean result, this is arithmetic-state realizability with the height check external. Classes start grouped by current output and then split by the ordered pair of successor classes. The number at stabilization is both an attainable register size and a lower bound: earlier partitions distinguish exactly the suffixes up to their displayed depth. The code enumerates affine words symbolically and checks all four registers.

```js
const M=2187, p=(M+1)/2;
const states=[...Array.from({length:M},(_,r)=>[r,0]),
              ...Array.from({length:M/3},(_,r)=>[3*r+2,1])];
const id=(r,b)=>b?M+(r-2)/3:r;
const next=states.map(([r])=>[id(r*p%M,0),id((3*r+1)*p%M,1)]);
const words=[];
function grow(w,a,c,d){
  if(a<d){if(M%d)throw Error(w);words.push([w,a,c,d]);return;}
  if(w.length===12)return;
  grow(w+'E',2*a,2*c,d);
  grow(w+'O',2*a,2*c-d,3*d);
}
grow('EE',4,0,1);
const reads=states.map(([r,b])=>b?words.filter(([w,a,c,d])=>(a*r+c)%d===0)
  .map(([w])=>w).sort((a,b)=>a.length-b.length||a.localeCompare(b))
  :r%3===2?['O']:[]);
const two=reads.flatMap((W,i)=>W.length===2?[states[i][0]]:[]);
if(two.join()!=='410,1316,1982,2153'||Math.max(...reads.map(W=>W.length))!==2)throw Error('multiplicity');
function ids(A){const S=new Map();return A.map(x=>{if(!S.has(x))S.set(x,S.size);return S.get(x);});}
function refine(read){
  let C=ids(reads.map(read)), old=0, trace=[];
  for(;;){
    const k=new Set(C).size;
    if(k===old)return [k,trace.length-1,trace.at(-2)];
    old=k;trace.push(k);C=ids(next.map(([a,b],i)=>[C[i],C[a],C[b]].join()));
  }
}
const stats=[W=>+(W.length>0),W=>W[0]?.length??0,W=>W.length,W=>W.join(',')].map(refine);
if(JSON.stringify(stats)!=='[[942,154,940],[963,154,961],[946,90,944],[967,90,965]]')throw Error(JSON.stringify(stats));
```

The transferable device is to compare arithmetic first-crossing antichains before combining a height cutoff and a square gate. This extends the short near-wall read only; it neither bounds longer witnesses nor proves global descent.

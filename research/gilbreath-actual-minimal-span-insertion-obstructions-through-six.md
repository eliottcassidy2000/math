# Actual consecutive-prime insertion tests through six named optional sites

This strengthens the [actual three-slot example](https://github.com/eliottcassidy2000/math/blob/8da5db00461cb8e659e90172ec4717a3acf9ffdb/research/gilbreath-prime-insertion-complex-universality-and-next-prime-gap.md). Fix two prime endpoints x,x+E and m named optional offsets B strictly between them. Demand that **every proper subset** of B be realized as exactly the interior prime set for some translate, and all m together be impossible above the tested wheels. The following patterns realize the entire proper-subset family unconditionally, even with no extra primes allowed in the interval.

| m | Minimum wheel-obstructed span E | A full actual template B | Largest start needed to see every proper subset |
|---:|---:|---|---:|
| 3 | 14 | 6, 8, 12 | 509 |
| 4 | 20 | 2, 6, 8, 14 | 3299 |
| 5 | 22 | 4, 6, 10, 12, 16 | 12637 |
| 6 | 28 | 6, 10, 12, 16, 18, 22 | 678631 |

The upper bounds in the final column are obtained by the smallest starts for each mask of the displayed template. The span optimum is for a uniform modular obstruction, not for conjectural global nonoccurrence of an otherwise admissible pattern. No prime-tuple conjecture is used for the positive witnesses or the obstruction of the full set.

## Minimality proof

For distinct odd primes, all offsets are even. A full-set obstruction at p that disappears after any one optional site is removed requires each optional site to supply a different residue absent from the two mandatory endpoints. Thus m<p≤m+2. At m=3 and 4 the only p is 5; at m=5 and 6 it is 7. Every proper subset is admissible above the largest wheel iff each immediate deletion is, by downward closure. For each smaller even span E, enumerate the m-subsets of the E/2−1 even interior offsets. Test just primes up to m+2, since the complete pattern has m+2 points. The code below exhausts all of them. The six-slot winner is unique: its endpoints have the same residue mod 7, so E is a multiple of 14; E=14 fills 3 even after some deletions. At E=28 the exhaustive test leaves the listed single shape.

## Witness register

Masks are ordered numerically (least significant bit = first optional offset); the last mask is excluded by the wheel. Only the positions strictly between the endpoints are optional; every excluded even offset was checked and the odd offsets are automatically composite at an odd start.

- m=3, span 14: `113, 83, 359, 23, 509, 47, 89`.
- m=4, span 20: `887, 521, 947, 107, 1193, 1229, 653, 191, 317, 3167, 353, 1997, 359, 3299, 593`.
- m=5, span 22: `1129, 2857, 3637, 2797, 787, 499, 2287, 457, 619, 397, 4651, 2707, 409, 127, 271, 1867, 3391, 3187, 541, 6547, 241, 12637, 157, 37, 661, 487, 151, 67, 337, 1597, 31`.
- m=6, span 28: `2971, 1123, 1249, 2851, 4099, 3631, 3109, 2791, 3643, 4903, 2053, 2383, 3331, 2281, 46171, 1291, 1381, 1231, 691, 3691, 3499, 6361, 1021, 37561, 6763, 1033, 4201, 4993, 66931, 20341, 811, 1861, 1951, 4051, 1879, 3181, 20521, 4651, 4231, 18121, 5281, 541, 241, 14731, 1201, 151, 631, 31, 3889, 991, 919, 449671, 1531, 3301, 421, 61, 4111, 331, 68881, 678631, 211, 2671, 1471`.

## Replay

```js
const expected=[[3,14,2],[4,20,4],[5,22,2],[6,28,1]];
const profiles=[[3,14,[6,8,12],[113,83,359,23,509,47,89,0]],[4,20,[2,6,8,14],[887,521,947,107,1193,1229,653,191,317,3167,353,1997,359,3299,593,0]],[5,22,[4,6,10,12,16],[1129,2857,3637,2797,787,499,2287,457,619,397,4651,2707,409,127,271,1867,3391,3187,541,6547,241,12637,157,37,661,487,151,67,337,1597,31,0]],[6,28,[6,10,12,16,18,22],[2971,1123,1249,2851,4099,3631,3109,2791,3643,4903,2053,2383,3331,2281,46171,1291,1381,1231,691,3691,3499,6361,1021,37561,6763,1033,4201,4993,66931,20341,811,1861,1951,4051,1879,3181,20521,4651,4231,18121,5281,541,241,14731,1201,151,631,31,3889,991,919,449671,1531,3301,421,61,4111,331,68881,678631,211,2671,1471,0]]];
function templates(m,E) {
 const out=[];
 const fills=(A,p)=>new Set(A.map(x=>x%p)).size===p;
 const ps=[2,3,5,7].filter(p=>p<=m+2);
 function rec(B,x){
   if(B.length===m){
     const U=[0,...B,E], bad=ps.filter(p=>fills(U,p));
     if(bad.length&&bad.every(p=>B.every((_,j)=>
       !fills(U.filter((_,i)=>i!==j+1),p))))out.push(B);
     return;
   }
   for(let y=x;y<=E-2*(m-B.length);y+=2)rec([...B,y],y+2);
 }
 rec([],2); return out;
}
function assert(b){if(!b)throw Error("insertion replay");}
const N=700000, comp=new Uint8Array(N+1);
comp[0]=comp[1]=1;
for(let p=2;p*p<=N;p++)if(!comp[p])for(let x=p*p;x<=N;x+=p)comp[x]=1;
for(const [m,E,w] of expected){
 for(let d=2;d<E;d+=2)assert(templates(m,d).length===0);
 assert(templates(m,E).length===w);
}
for(const [m,E,B,W] of profiles){
 assert(templates(m,E).some(C=>C.join()===B.join()));
 const first=Array(1<<m).fill(0), stop=Math.max(...W);
 for(let p=11;p<=stop;p+=2){
   if(comp[p]||comp[p+E])continue;
   let mask=0,ok=true;
   for(let j=2;j<E;j+=2)if(!comp[p+j]){
     const i=B.indexOf(j); if(i<0){ok=false;break;} mask|=1<<i;
   }
   if(ok&&!first[mask])first[mask]=p;
 }
 assert(first.join()===W.join()&&!W.at(-1));
}
```

## Connection to Boolean constraints

The m optional sites give the relation of all bit strings except the all-one string. It is not definable as a conjunction of constraints each mentioning fewer than m **visible** sites: every such projection is the full cube. The three-site example already rules out binary 2-SAT with existential binary auxiliaries by majority closure; the higher-arity result here is a literal visibility statement, not a claim that hidden auxiliary variables cannot reduce clause width. The [Mondrian seam distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/1cd7815d9e397518deef1c8b025d43f606ef1d5e/abstract-concepts/two-terminal-weighted-compilation-versus-integral-lift.md) gives an independent example of a projection that drops the witness; the [cap-ten overlap calculation](https://github.com/eliottcassidy2000/math/blob/32471689ed76646b647b6884dc6b02e6306563ff/research/gilbreath-gap-ten-extremal-run-pair-and-triple-separation.md) separates full union from tests on its faces; and the [Witt precision image](https://github.com/eliottcassidy2000/math/blob/d1d33e09f17fadc0f933b26aeb62b05fb79a9a95/research/rh-witt-precision-images-and-divided-ghost-obstructions.md) similarly separates finite-level pass from exact lifting. These are prompts, not proofs about the prime offsets or reductions to tilings.

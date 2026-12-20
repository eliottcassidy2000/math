# A named interior prime veto beyond the 19-wheel

[Riemann's fixed-last-gap veto](https://github.com/eliottcassidy2000/abstract-structures/blob/d81e16593daa7b77c232bc6356afded75c1b5198/abstract-concepts/gilbreath-right-driver-last-gap-fixed-wheel-veto.md) detects one edit uniformly modulo three. The following edit has the same two anchors and the same raw span as a genuine prime block, keeps the last gap positive and unchanged, and has a positive reconstruction that survives every prime wheel through 19. It then takes one named 23-test to remove the last reconstruction.

The consecutive primes are

    941,947,953,967,971,977,983,991,997,1009 | 1013.
    raw half-gaps:  3,3,7,2,3,3,4,3,6
    right driver:  6,3,2,2,1,0,2,1,1
    edited driver: 6,3,2,2,1,0,0,3,1

The edit moves two units between the two marked interior driver coordinates (6→7, zero-based). Both driver sums are 18, both open with the raw last gap 6, and all their ordered parities agree. The genuine driver has no gap hole (successive dominance margins are nonnegative). At the actual next half-gap 2, its fold is 0; the edited fold is 2. This tests the local fold and is not a claim of failure at the full wall starting from 2.

The edited driver has 38 positive integer half-gap preimages with span 34 (ordinary span 68). Anchoring at 941 and testing all reconstructed vertices for divisibility, 4 survive prime 3, just 1 survives primes 3 and 5, and that same word persists through 19:

    941,943,961,967,971,977,983,991,997,1009.

This leaves a short named arithmetic certificate: the first interior candidate 943 is 23·41. Independently the second interior candidate 961 is 31². The existence of a survivor through 19 rules out a proof using only whether the *listed* sites pass that wheel. One could also reject its consecutiveness using the omitted prime 947, a different named test. Neither the edited tape nor its survivor is a prime block.

## Exact backward read

A new earlier half-gap x added to a reconstructed suffix changes only its new left edge. The bottom value is the composition of |x−c| over the *old left edge* of that suffix. Therefore all preimages are obtained by reversing the old left edge and branching at each level to c±height when nonnegative; equality merges the branches. Filter x≥1 and remaining half-span at each step. This keeps the left comparison path, not only the already given right driver. In particular every nonnegative driver with positive first entry has some positive raw preimage if span is unrestricted: at each prepend step take x equal to the sum of that suffix's old left-edge values plus the requested new bottom value, using the all-subtraction branch. Positivity by itself cannot rule out interior transfers.

~~~js
function left(a){const r=[];while(a.length){r.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return r;}
const P=[941,947,953,967,971,977,983,991,997,1009,1013];
const prime=x=>{for(let p=2;p*p<=x;p++)if(x%p===0)return false;return x>1;};
const found=[];for(let x=941;x<=1013;x++)if(prime(x))found.push(x);
if(found.join()!==P.join())throw Error("consecutive");
const g=P.slice(1,-1).map((p,i)=>(p-P[i])/2),d=left(g.slice().reverse());
const e=d.slice();e[6]-=2;e[7]+=2;
if(d.join()!=="6,3,2,2,1,0,2,1,1"||e.join()!=="6,3,2,2,1,0,0,3,1")throw Error("driver");
const fold=z=>z.reduce((x,y)=>Math.abs(x-y),2);
let m=1;for(const x of d.slice().reverse()){if(x>m)throw Error("hole");m+=x;}
if(fold(d)!==0||fold(e)!==2)throw Error("append");
const S=34, words=[];
function extend(g,s){
 if(g.length===e.length){if(s===S)words.push(g);return;}
 let v=[e[g.length]],L=left(g);
 for(let i=L.length-1;i>=0;i--)
   v=[...new Set(v.flatMap(x=>[L[i]+x,L[i]-x]).filter(x=>x>=0))];
 for(const x of v)if(x>0&&s+x+e.length-g.length-1<=S)extend([x,...g],s+x);
}
extend([e[0]],e[0]);
let lists=words.map(g=>{let w=[941];for(const x of g)w.push(w.at(-1)+2*x);return w;});
const counts=[lists.length];
for(const r of [3,5,7,11,13,17,19,23]){
 lists=lists.filter(w=>w.every(p=>p%r));counts.push(lists.length);
 if(r===19&&lists[0]?.join()!=="941,943,961,967,971,977,983,991,997,1009")throw Error("witness");
}
if(counts.join()!=="38,4,1,1,1,1,1,1,0")throw Error(counts);
~~~

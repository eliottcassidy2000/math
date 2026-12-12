# One of the four circulant pockets implies all the others

**Proved.** In [Hadamard's four local templates](https://github.com/eliottcassidy2000/math/blob/0ccd4915e87721a4bc3fb2704440473df09d8b3c/05-knowledge/results/hadamard_erdos151_all_circulant8_local_three_phase_modules_20261212.md),
the common palette 780 is not isolated. **Every** three-phase palette
for the order-12 pocket with steps 1,2,4,5 also works, in listed
step order, for the corresponding order-15, 18 and 24 pockets.
There are 90 such palettes on named phases and named colors.
The inclusion has a short Boolean proof; the individual counts
are 90, 108, 126 and 162.

This refines Hadamard's circulant subclass proof. It does not
extend the graph class or prove unrestricted Erdős #151.

## The two implications

Write a_i,b_i,c_i,d_i for the four step-type colors at phase i∈Z/3.
For a triangle we require its three colors to be not all equal (NAE).
Orient step s from x to x+s with color at x mod 3; an edge at
negative s uses the color at its other endpoint.

For the order-12 pocket the NAE clauses consist of all three phase
translates of these five triples, and one more triple:

    a0 a2 b2      a0 c2 d2      a0 c1 d0
    b0 b1 c1      b0 d1 d2      c0 c1 c2  (only once)

The order-15 pocket drops the orbit of b0 d1 d2 and the all-c triple,
and adds the all-d triple. The order-18 pocket keeps the first, fourth,
and fifth orbits, drops the others, and adds the orbit of c0 c2 d2.
The order-24 pocket keeps the first and fourth orbits and adds
both of those missing requirements. The lists are obtained by
enumerating edges in the cyclic link of 0 and translating by each
of the three starting phases. The replay below lists the full
clauses directly from the four cyclic step sets.

1. **The all-d triple.** If all d are 0, translate b0 d1 d2 to
   force all b to 1. Then translate b0 b1 c1 to force all c to 0,
   a contradiction. Color exchange gives the case where all d are 1.
2. **The c0 c2 d2 orbit.** Suppose c0=c2=d2=0. Then c1=1.
   The triples a0 c2 d2 and a2 c0 d2 force a0=a2=1.
   The triple a0 a2 b2 forces b2=0. Now b1 b2 c2 and b0 b2 c0
   force b0=b1=1. This contradicts b0 b1 c1. Phase translation
   and color exchange cover every forbidden pattern.

Both derived clauses are therefore consequences of the order-12
test. This explains why a valid mask there automatically transfers
even though the triangle lists are different. The direction of
implication is strict for all three other pockets, as the counts show.

## Count and the older 780

Normalizing the c row by phase rotation and global color exchange
sets it to binary mask 1 in little-endian digits. The only d masks
are 2, 3 and 6, giving respectively 7, 4 and 4 admissible ordered
(a,b) pairs. Restoring six distinct c rows gives 6(7+4+4)=90.
The executable check enumerates all 4096 masks, not a sample.

The same integer [780 in the old doubled-top Lonely Runner check](https://github.com/eliottcassidy2000/math/blob/2a329ea64bbcb3342faf07253f54ecfff331fe0b/05-knowledge/results/lrc_spectrum_gap_mediants_codex_s16.out)
is the recorded gap-depth at k=19 with optimum 2/39. Here 780
is a binary mask encoding a marked color assignment. The numerical
echo suggested checking which parts of the assignment were necessary;
there is no identification of gap-depth with a color mask. Another
[27 in the ternary tetrahedral seam](https://github.com/eliottcassidy2000/math/blob/2a329ea64bbcb3342faf07253f54ecfff331fe0b/05-knowledge/results/hardy_ternary_shared_face_breaks_factor_nine_20261211.md)
counts underlying reports: adding a marked face read changes which
torsion survives. It is distinct from the order-27 circulant
certificate and does not imply the Boolean clauses.

```js
const P=[[12,[1,2,4,5]],[15,[1,2,4,5]],[18,[1,2,4,8]],[24,[1,2,4,8]]];
function clauses(n,s){
 const D=new Map(s.flatMap((x,i)=>[[x,[i,0]],[n-x,[i,1]]]));
 const C=new Set();
 for(const u of D.keys())for(const v of D.keys())if(u<v&&D.has(v-u))
  for(let p=0;p<3;p++){
   const f=(x,d)=>{let [i,neg]=D.get(d);return 3*i+(x+(neg?d:0))%3;};
   C.add([...new Set([f(p,u),f(p,v),f((p+u)%3,v-u)])].sort((a,b)=>a-b).join(","));
  }
 return [...C].map(k=>k.split(",").map(Number));
}
const pass=(c,x)=>c.every(L=>L.some(i=>(x>>i&1)!==(x>>L[0]&1)));
const S=P.map(z=>{const C=clauses(...z);return Array.from({length:4096},(_,i)=>i).filter(x=>pass(C,x));});
if(S.map(s=>s.length).join()!=="90,108,126,162"||
 S[0].some(x=>S.slice(1).some(s=>!s.includes(x))))throw Error("inclusion");
const count=[2,3,6].map(d=>S[0].filter(x=>(x>>6&7)===1&&(x>>9&7)===d).length);
if(count.join()!=="7,4,4")throw Error("normalized count");
console.log({counts:S.map(s=>s.length),common:S[0].length,normalized:count});
```

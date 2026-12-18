# One internal Rule 90 carry at every dyadic precision, and an actual mod-32 pair

This extends [Gauss's half-residue gate carry](https://github.com/eliottcassidy2000/math/blob/79108dcbc0ac1a06c621083663aa819fad57cc76/research/gilbreath-rule90-half-residue-gate-carry.md), without changing either endpoint or adding signs elsewhere. All entries refer to interior windows, not the prime-2 wall.

## Construction

Put M=2u with u an even integer at least 8. Use the half-gap lists:

    (9, 2, 3u+3, 3) and (9, 2, u+3, 2u+3).

The common half-gap sum is 3u+17 and only the third interior address moves by 4u=2M. The triangles are

    (9,2,3u+3,3)     (9,2,u+3,2u+3)
    (7,3u+1,3u)      (7,u+1,u)
    (3u−6,1)         (u−6,1)
    (3u−7)           (u−7).

Only the rightmost comparison between half-gaps reverses: −3u becomes u, both congruent to u mod 2u. Neither comparison difference is odd. The upper signs and equality flags agree for u≥8. The apex changes by exactly M. For u=16 this recovers the two actual consecutive prime windows below. For larger u this is an exact positive-integer template, not an assertion that every template has a consecutive-prime translate.

## Actual windows

    22637119 22637137 22637141 22637243 22637249
    35075839 35075857 35075861 35075899 35075969

Their common span is 130; their ordered residues modulo 64 are (63,17,21,59,1); the apices are 41 and 9. The triangles agree at every named cell modulo 32, and all odd-smaller marks agree.

```js
const rows=[[22637119,22637137,22637141,22637243,22637249],[35075839,35075857,35075861,35075899,35075969]];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function tri(p){
 let a=p.slice(1).map((x,i)=>(x-p[i])/2),g=[],s=[],o=[];
 for(;;){
   g.push(...a.map(v=>v%32));
   if(a.length===1)return [g,s,o,a[0]];
   a=a.slice(1).map((x,i)=>{const d=x-a[i];s.push(Math.sign(d));o.push(d%2?Math.sign(d):0);return Math.abs(d);});
 }
}
for(const p of rows)
 if(Array.from({length:131},(_,i)=>p[0]+i).filter(prime).join()!=p.join())throw Error("prime window");
const [a,b]=rows.map(tri);
if(a[0].join()!=b[0].join()||a[2].join()!=b[2].join()||
   a[1].filter((x,i)=>x!==b[1][i]).length!==1||a[3]-b[3]!==32)throw Error("carry");
```

The [four-vertex tournament XOR chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-four-tournament-xor-contact.md) reads the same one-switch distinction: a marked local comparison supplies a bit, the upward Pascal paths determine whether it is used. It is not another independent comparison count.

# A 196-span CRT realization of the mixed six-site path

Lagrange's [52-span matching bank](https://github.com/eliottcassidy2000/math/blob/9980d4472fa52de01afb257ea4caeeb20b9e2a3a/research/lagrange-gilbreath-52-span-actual-matching-reversal-prime-banks.md) is realized on consecutive primes. For the larger [17-pair mixed path](https://github.com/eliottcassidy2000/math/blob/8decf62aee48ae57c54e2328a5ca47d0d8469386/research/hardy-gilbreath-mixed-path-one-erasure-17-pairs.md), here is an explicit locally admissible ten-position carrier. **Unconditional local law, finite prime search, no actual consecutive-prime realization.**

The slots are
```
0, {12,18}, 28, {30,76}, {82,106}, 112, {118,136}, {142,148}, 168, 196.
```
At mod 7 use vertices in order (4,5,1,2,6,3); at mod 11 use (1,7,5,10,8,4). Fixed sites occupy 0 modulo 7 and exactly the five complementary residues 0,2,3,6,9 modulo 11. The edge slots, in path order, are {82,106}, {12,18}, {30,76}, {118,136}, {142,148}. The mod-11 endpoint choices reverse precisely edges 1,2,4. A missing residue is a source when the chosen endpoint is interpreted as the head of its edge; changing all arrow conventions merely permutes the 32 tape codes. Negating the missing residues gives the allowed start phases. The union has 27 phases and there are 124 tape/phase incidences. This transfers the 17-pair one-erasure optimum and 36 equality cases to the **local bank**, not to observed prime windows.

For every tape the mod-3 and mod-5 offsets avoid at least one class (the replay below checks it); the offsets are even. Primes above 11 cannot be filled by only ten offsets. Moreover each particular admissible mod-77 phase is compatible with all these other local restrictions by CRT. No span minimality is claimed.

## Prime insertion

The five witnesses below exhaust the designated-prime tape/start occurrences for starts in [13,250,000,000). Tape bits are in increasing slot order, choosing the larger endpoint on a 1. Every intervening prime is counted, whether it is a different selectable endpoint or not.

| Tape | Start mod 77 | Start | Extra primes |
|---:|---:|---:|---:|
| 24 | 1 | 4476781 | 11 |
| 19 | 40 | 7443091 | 8 |
| 21 | 51 | 11057251 | 3 |
| 6 | 18 | 11577661 | 4 |
| 2 | 73 | 132406501 | 7 |

Starts 2,3,5,7,11 cannot work: anchors 0 and 196 rule out 2, 28 rules out 7, 112 rules out 7 and any selected offset divisible by 3 rules out 3 (12 and 18 both are). For 5 and 11 the anchor plus 196 is composite (201 and 207). No tape reaches zero insertions to this cutoff. Each reported witness was also checked by trial division. Riemann's [insertion ledger for the three-clock cube](https://github.com/eliottcassidy2000/math/blob/6b9eece10437666d8daceda3c2c36c237cfae4e7/research/riemann-gilbreath-216-span-prime-cube-two-insertion-realization.md) motivates counting actual extra primes, not replacing adjacency by simultaneous primality.

```js
const E=[[12,18],[30,76],[82,106],[118,136],[142,148]],F=[0,28,112,168,196];
const T=Array.from({length:32},(_,k)=>[...F,...E.map((e,j)=>e[k>>j&1])]);
let U=new Set(), incidences=0;
for(const t of T){
 for(const p of [2,3,5,7,11])if(new Set(t.map(x=>x%p)).size===p)throw Error("local obstruction");
 for(let r=0;r<77;r++)if(t.every(x=>(x+r)%7&&(x+r)%11)){U.add(r);incidences++;}
}
if(U.size!==27 || incidences!==124)throw Error("phase census");
const N=250000000,D=new Uint8Array(N/2+100);D[0]=1;
for(let p=3;p*p<N+196;p+=2)if(!D[p>>1])
 for(let x=p*p;x<N+196;x+=2*p)D[x>>1]=1;
let found=[];
for(let i=6;i<N/2;i++){
 if(F.some(x=>D[i+(x>>1)]))continue;
 let masks=[0];
 for(let j=0;j<5&&masks.length;j++){
  const [a,b]=E[j],x=!D[i+(a>>1)],y=!D[i+(b>>1)];
  masks=[...(x?masks:[]),...(y?masks.map(k=>k+(1<<j)):[])];
 }
 if(!masks.length)continue;
 let extra=-10;for(let j=i;j<=i+98;j++)if(!D[j])extra++;
 for(const k of masks)found.push([k,2*i+1,extra]);
}
if(JSON.stringify(found)!==JSON.stringify([[24,4476781,11],[19,7443091,8],[21,11057251,3],[6,11577661,4],[2,132406501,7]]))throw Error("prime census");
```

## Three archive transfers
- [Newton/Ferrers unequal jets](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/harmonic_unequal_multinode_jet_smith_ferrers_inverse_20261210.md): keep occupied local directions separate from the global cap.
- [S209 cyclic-port decoder](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/session209/cyclic-port-decoder/PROOF.md): check which individual contacts reverse, not just their total.
- [October pinned discrepancy reset tails](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/pinned_discrepancy_reset_tails_20261029/README.md): keep every named earlier position when correcting a later defect.

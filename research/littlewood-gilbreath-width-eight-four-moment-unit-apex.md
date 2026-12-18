# Width eight needs five integer moments, even with a strict unit apex

There are two eight-gap integer templates with identical pins, the same first **four exact power sums**, and the same complete comparison tape with no ties, but with apices **1 and 188,002,977**. Hence the exact integer repair threshold at width eight is five: once the three nonzero pinned offsets are removed, Newton identities recover the five free offsets from their first five moments. This fills the width-eight case between the [three-moment width-seven obstruction](https://github.com/eliottcassidy2000/math/blob/a458fae534b3b2b32998e796f7b9ef69b1b34f49/research/riemann-gilbreath-width-seven-unit-apex-three-moment-collision.md) and the [five-moment width-nine obstruction](https://github.com/eliottcassidy2000/math/blob/39b74fbdac98d551cf1b119168313eab807c2ad1/research/gilbreath-width-nine-five-moment-pascal-obstruction.md).

## Use the right ideal solution, not just the smallest one

An even symmetric ideal Prouhet–Tarry–Escott solution of size ten yields a size-five ideal solution by squaring its positive radii. The radii here are Letac's older, larger solution, recorded in section 2.6 of [Borwein, Lisoněk and Percival, Computational investigations of the Prouhet–Tarry–Escott problem](https://www.daemonology.net/papers/pte.pdf). This particular solution is useful because after squaring its two triples of internal comparison rows already agree on the five free sites: `+-+ / +- / +`. The two smaller size-ten examples in the same paper fail this internal sign test after squaring. Neither choice of outside pins could fix a disagreement wholly inside the free sites.

Shift the squared quintets by 136604502, and use common pins (0,110405244,1286452419,3322801697). The full templates are:
```
0,110405244,136794598,277192951,554766103,563729391,700667002,1286452419,3322801697
0,110405244,136604646,277762663,545897863,572787727,700097146,1286452419,3322801697
```
The full signs are `-++-+++ / +++-++ / -++++ / +-++ / -++ / ++ / +`. Their right-edge difference is entrywise nonnegative, starting with zero and ending with 188002976. The last common gap is exactly one more than the larger of the two right-edge sums before the last site was added. It makes every new crossing strict and the smaller apex exactly one.

## Arithmetic and wheel check

```js
const L=[
 [0,110405244,136794598,277192951,554766103,563729391,700667002,1286452419,3322801697],
 [0,110405244,136604646,277762663,545897863,572787727,700097146,1286452419,3322801697]
];
function moment(a,k){return a.reduce((s,x)=>s+BigInt(x)**BigInt(k),0n);}
function fold(a){
 let x=a.slice(1).map((v,i)=>v-a[i]),s=[],r=[];
 while(x.length){
  r.push(x.at(-1));if(x.length===1)break;
  const y=x.slice(1).map((v,i)=>v-x[i]);
  s.push(y.map(v=>v>0?"+":v<0?"-":"0").join(""));x=y.map(Math.abs);
 }
 return [s.join("/"),x[0],r];
}
if([1,2,3,4].some(k=>moment(L[0],k)!==moment(L[1],k)))throw Error("moments");
const [A,B]=L.map(fold);
if(A[0]!==B[0]||A[0].includes("0")||A[1]!==188002977||B[1]!==1
  ||!A[2].every((x,i)=>x>=B[2][i]))throw Error("signed fold");
```

To preserve a unit apex and impose any finite odd wheel bank, multiply every site except the final one by an odd scale M divisible by the wheel primes and all odd primes ≤18. The common final site becomes M(3322801697−1)+1. Then the two apices are 1 and 188002976M+1, the comparison tapes are unchanged, and the exact four moments still match. At each small odd wheel the joint doubled site offsets lie in at most two residue classes, 0 and 2; larger primes cannot be exhausted by the joint set. This is a strict jointly admissible pair, not an actual consecutive-prime realization.

One can also extend to every larger width: append a common gap one more than the larger right-edge sum, as in the [unit-apex padding rule](https://github.com/eliottcassidy2000/math/blob/bb6315440126fcde3b98ea81bbce6b2abc14db4c/research/heraclitus-gilbreath-three-moment-unit-strict-all-widths.md). The entrywise ordered edge differences become the opposite signed prefix sums, so they cannot cancel. Scale just before the final unit step to impose a wheel bank at the chosen width. The four-moment obstruction persists; this does not claim a sharp number of moments at widths above eight.

# Unconditional optimal prime panels for the finite Gilbreath seed

For the first 262,144 half-gaps after 3, with the standard same-parity bands (1 and 2 fixed), these witnesses establish all three necessary bounds for forcing the **whole integer row 110** by testing prime divisibility of candidate positions:

- At least **nine** prime tests, without insisting that 3 and 5 be in the panel and without any cutoff.
- A largest test prime of at least **1223**.
- At least **ten** tests if every test prime is below **1409**.

Together with [Shannon's exact nine- and ten-prime panels](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md), this gives the complete Pareto frontier **(9,1409), (10,1223)** for (number of tests, largest test prime), with zero magnitude queries. The lower bounds hold even when the true final prime is supplied. They do not address an acquisition protocol with other types of readings, or later binary cooling.

## Two-gap witnesses

Flip the two listed zero-based indices to the only other value in their respective bands. The flips have opposite signs. Proposed positions shift by 4 or −4 after the first edit, and rejoin immediately after the second. All other positions are genuine primes, so a divisibility test can reject the proposed tape only by hitting a prime divisor of a shifted position. These are the **full** rejection sets, not just intersections with the published panels.

| First edit | Second edit | Number of changed seed cells | Full rejection set |
|---:|---:|---:|:---|
| 149684 | 149685 | 3 | 3, 74471 |
| 141721 | 141722 | 2 | 5, 75821 |
| 149680 | 149681 | 12 | 13, 154667 |
| 149678 | 149680 | 12 | 71, 1409, 1427, 28319 |
| 202315 | 202317 | 2 | 761, 1237, 2251, 3659 |
| 224658 | 224659 | 16 | 1223, 2549 |
| 224661 | 224662 | 12 | 7, 43, 10357 |
| 149677 | 149679 | 4 | 17, 101, 1171, 1409, 1427 |
| 141718 | 141719 | 2 | 19, 67, 1489 |
| 149683 | 149684 | 4 | 47, 179, 239 |

All ten rows have disjoint nonempty rejection sets after restricting to primes below 1409. Before restricting, delete row 8 (first edit 149677); the remaining nine full sets are pairwise disjoint. The sixth row can only be rejected by 1223 or 2549. The merger at 1409 is literal: rows 4 and 8 both move an intermediate candidate position to 2010643 = 1409 × 1427.

## Exact replay

```js
const N=262144,D=110,S=new Uint8Array(4000001),P=[];
for(let x=2;x<S.length&&P.length<N+2;x++)if(!S[x]){
 P.push(x);for(let k=x*x;k<S.length;k+=x)S[k]=1;
}
if(P.at(-1)!==3681151)throw Error("fixture");
const raw=Int16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2);
const flip=x=>x<3?0:(((x-3)&2)?-2:2);
function factors(v){let out=[];for(let p=2;p*p<=v;p++){if(v%p===0)out.push(p);while(v%p===0)v/=p;}if(v>1)out.push(v);return out;}
function fold(x){for(let t=0;t<D;t++)x=x.slice(1).map((y,i)=>Math.abs(x[i]-y));return x;}
const W=[{"i":149684,"j":149685,"seed":3,"V":[[2010717,[3,74471]]]},{"i":141721,"j":141722,"seed":2,"V":[[1895525,[5,75821]]]},{"i":149680,"j":149681,"seed":12,"V":[[2010671,[13,154667]]]},{"i":149678,"j":149680,"seed":12,"V":[[2010643,[1409,1427]],[2010649,[71,28319]]]},{"i":202315,"j":202317,"seed":2,"V":[[2784487,[1237,2251]],[2784499,[761,3659]]]},{"i":224658,"j":224659,"seed":16,"V":[[3117427,[1223,2549]]]},{"i":224661,"j":224662,"seed":12,"V":[[3117457,[7,43,10357]]]},{"i":149677,"j":149679,"seed":4,"V":[[2010607,[17,101,1171]],[2010643,[1409,1427]]]},{"i":141718,"j":141719,"seed":2,"V":[[1895497,[19,67,1489]]]},{"i":149683,"j":149684,"seed":4,"V":[[2010707,[47,179,239]]]}];
const seen=new Set(), unlimited=new Set();
function adjoin(a,b){if(!b.size||[...b].some(q=>a.has(q)))throw Error("not disjoint");for(const q of b)a.add(q);}
W.forEach(({i,j,seed,V},r)=>{
 const f=flip(raw[i]);if(!f||f!==-flip(raw[j]))throw Error("band or span");
 const a=i-D,b=j+D+1,base=raw.slice(a,b),alt=base.slice();alt[i-a]+=f;alt[j-a]-=f;
 const x=fold(base),y=fold(alt);if(x.reduce((n,z,k)=>n+ +(z!==y[k]),0)!==seed||!seed)throw Error("seed");
 const v=Array.from({length:j-i},(_,k)=>{const n=P[i+k+2]+2*f;return [n,factors(n)];});
 if(JSON.stringify(v)!==JSON.stringify(V))throw Error("factor");
 const all=v.flatMap(x=>x[1]);
 adjoin(seen,new Set(all.filter(q=>q<1409)));
 if(r!==7)adjoin(unlimited,new Set(all));
 if(r===5&&Math.min(...all)!==1223)throw Error("cutoff witness");
});
console.log("Nine unrestricted disjoint obligations; ten below 1409.");
```

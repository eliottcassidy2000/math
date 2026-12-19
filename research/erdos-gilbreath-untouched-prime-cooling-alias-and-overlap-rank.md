# Unedited prime windows with identical mod-16 fronts cool at different depths

**Scope:** exact finite local obstruction and a separate exact cap-two seam law. Neither is a counterexample on the anchored prime-2 wall.

For a consecutive odd-prime window take positive half-gaps, and write its right front as the cells ending at its last prime, in increasing depth. Append a half-gap h by y[0]=h, y[i+1]=|y[i]−x[i]|. First cooling means the least old depth i with x[i]≥2 and y[i+1]≤1.

The earlier [single-site mod-4 example](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md) uses overlapping prime deletions. These two entirely unedited consecutive prime packets do not:

| Consecutive primes (ending with the append) | Old half-gaps | Old front | New front | First old depth cooled |
|---|---|---|---|---:|
| 710389, 710399, 710441, 710443, 710449, 710459 | 5,21,1,3 | 3,2,18,14 | 5,2,0,18,4 | 1 |
| 498679, 498689, 498691, 498733, 498739, 498749 | 5,1,21,3 | 3,18,2,14 | 5,2,16,14,0 | 3 |

The common appended half-gap is 5. The old prime spans are both 60. Every old coordinate agrees modulo 16, every old cell is hot, the histograms and max 18 agree, and the old apex is 14 in both. Even the old half-gap multiset agrees; the edit in the *pattern* is the transposition of two halves of the same short span, not an edit to either prime sequence. Exactly two old front coordinates differ, the minimum if the histogram is also kept. The decisive comparison is |2−2| versus |2−18|, at old depth 1. A distinct one-site control without the histogram is given by the unedited packets (286859,286873,286927,286973,286981) and (113213,113227,113233,113279,113287): old fronts (23,4,16) and (23,20,16), common append 4, first depths 2 and 1.

A [concurrent wider-window parity witness](https://github.com/eliottcassidy2000/math/blob/2442103b9cfc03285d99d745de1b37faa0f72368/research/littlewood-gilbreath-untouched-window-cooling-alias.md) also matches the *new* maximum. The mod-16 witness above matches stronger old summaries, but not the new maximum.

## The arithmetic template

Put T=m+5 with m≥4. The two old half-gap tapes (5,T,1,3), (5,1,T,3) produce fronts (3,2,m+2,m−2) and (3,m+2,2,m−2). Their mass and all the named summaries above agree, using modulus m. Their new fronts at h=5 are (5,2,0,m+2,4) and (5,2,m,m−2,0). These identities follow by consecutive folds. The two prime-offset sets are {0,10,10+2T,12+2T,18+2T,28+2T} and {0,10,12,12+2T,18+2T,28+2T}. Both are admissible exactly when T≡0 mod 3. At 2 there is only one residue; at 5 each covers at most four; at p≥7 there are only six sites. At 3, if T≡0 both miss a class; if T≡1 both cover; if T≡2 the first covers. Thus the pair passes all prime-wheel obstructions when m≡1 mod 3, but this does not force prime realizations or exclude interlopers. The displayed m=16 witness has both facts verified by trial division.

## The exact number of missing cap-two overlap marks

The [older staircase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) distinguishes a cell's physical address from its height toll. In the special alphabet {0,2}, we can isolate the entire address loss without an inequality. Take two intervals of a single row, with a contiguous union, overlap o (allow o=0 for touching intervals), and lengths both at least t+1. At depth t, even if their two *complete clipped rows* are cold, their union still has exactly r=max(0,t−o) untested output bits. In particular, overlap o≥t is necessary and sufficient for the separate cold certificates to imply union coldness for every compatible cap-two input. For a uniform binary seed conditioned on these two cold rows, the missing bits are independent fair bits, so joint extinction has probability 2^(−r).

To see this, write the intervals as [0,L) and [R,n). Divide heights by two; the full t-step map is D^t with D=1+shift over F2. The left report covers output starts 0 through L−t−1 and the right begins at R. The blind interval is [L−t,R), clipped to empty if its endpoints are reversed. The entire map onto n−t outputs is surjective: assign the first t inputs, then solve successively for each new rightmost input using the unit endpoint coefficient. Therefore every assignment on the blind interval has exactly 2^t seed lifts. In the worst case r additional named output reads are necessary even adaptively: a zero transcript that leaves one coordinate unqueried is compatible with the corresponding single-bit pulse. At a dyadic t each required mark can instead be computed as an XOR of two endpoints. This transport applies only to a genuine {0,2} row, not to parity labels on uncapped integer cells. The unedited prime example shows why replacing that premise by a residue register loses the comparison.

## Replay

```js
const P=[[710389,710399,710441,710443,710449,710459],
         [498679,498689,498691,498733,498739,498749]];
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;};
function add(a,h){const b=[h];for(const x of a)b.push(h=Math.abs(h-x));return b;}
const fold=g=>g.reduce(add,[]);
const first=(a,b)=>a.findIndex((x,i)=>x>=2&&b[i+1]<=1);
for(const p of P){
 let observed=[];for(let z=p[0];z<=p.at(-1);z++)if(prime(z))observed.push(z);
 if(observed.join()!==p.join())throw Error("consecutiveness");
}
const g=P.map(p=>p.slice(1).map((v,i)=>(v-p[i])/2));
const want=[[3,2,18,14],[3,18,2,14]];
for(let i=0;i<2;i++){
 const x=fold(g[i].slice(0,4)),y=fold(g[i]);
 if(x.join()!==want[i].join()||first(x,y)!==2*i+1)throw Error("prime folds");
}
for(let m=4;m<1000;m++){
 const a=[5,m+5,1,3],b=[5,1,m+5,3];
 if(first(fold(a),fold([...a,5]))!==1||first(fold(b),fold([...b,5]))!==3)throw Error("family");
}
let cases=0;
for(let n=3;n<=9;n++)for(let t=1;t<n;t++)for(let L=t+1;L<=n;L++)for(let R=0;R<L;R++)if(n-R>t){
 const outputs=new Set;
 for(let u=0;u<1<<n;u++){
  let x=Array.from({length:n},(_,i)=>(u>>i)&1);
  for(let s=0;s<t;s++)x=x.slice(1).map((z,i)=>z^x[i]);
  if(x.slice(0,L-t).some(Boolean)||x.slice(R).some(Boolean))continue;
  outputs.add(x.join(""));
 }
 if(outputs.size!==2**Math.max(0,t-(L-R)))throw Error("rank");
 cases++;
}
console.log(cases);
```

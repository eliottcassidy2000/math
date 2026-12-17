# 24-step signed adjacent bank with a shared mod-81 receipt

The [18-step adjacent companion bank](https://github.com/eliottcassidy2000/math/blob/8035565532d7def45b5e5de430eb99a3d9073d6d/research/collatz-signed-adjacent-cooling-eighteen-step-bank.md) extends to 24 steps: **4,750,640 of 8,388,608** odd dyadic parameter classes pass. Combining that bank with the exact mod-81 spill rule gives **424,819,488 of 679,477,248 classes**, about **62.5215%**, uniformly for every initial odd-run length m≥26, **on both signed rails**. These are the classes covered by the cited bank and spill receipts together. Nothing is claimed about descent on the remaining classes. At horizon 18, the same combined count on both rails is 6,511,052 of 10,616,832 (61.3276%).

The negative rail also has a square-source surprise: on its one-cooling branch, the first ordinary rival (length **m+5**) can already be square, whereas the positive rail needs **m+8**. This is an exact difference between two signed maps, not a statement about all positive Collatz orbits.

## Signed spill and square mark

Write s=±1 for the map whose odd shortcut is (3n+s)/2, and x=2^m u−s for u positive odd. In the one-cooling branch 3^m u−s≡2 mod 4 the word starts with 1^m 01 and lands at (3^(m+1)u−s)/4. In shifted height w=n+s the odd inverse is O(w)=2w/3 and the even inverse is E(w)=2w−s. Freshness forces E and then the next O is illegal. A second E cancels the offset, leaving W=3^(m+1)u on either rail. Set X=x+s=2^m u.

Now the [positive-rail proof](https://github.com/eliottcassidy2000/math/blob/66bf48a0780aa90f8eb9dd883ca1a17be5eb7138/research/collatz-one-cooling-spill-mod81-and-sharp-square-rival.md) transplants exactly: for s=−1 each relaxed path containing any extra E is higher than for s=+1, so the same lower bounds hold. The shortest all-O suffix succeeds iff 9|u, giving shifted output (8/9)X at total length m+5. If 9∤u, put d=v₃(u)∈{0,1}, v=u/3^d. The only possible shorter-than-or-equal-to-m+8 rescue inserts one extra E after m+1+d odd inverse moves. It succeeds iff 2^(m+2+d)v≡s mod 3^(4−d), and then gives shifted output (64/81)X−s(2/3)^(4−d)<X. Thus each rail has nine mod-81 classes from 9|u and two further classes, disjoint from those nine.

On the negative rail, if u=9v the original smaller source is 2^(m+3)v+1. It is square infinitely often within the one-cooling branch: put B=2^(m+3), choose odd square roots r of 1+B·3^m modulo 4B, and set v=(r²−1)/B. The residue is 1 mod 8, hence a square modulo this power of two, and v≡3^m mod 4 enforces the required branch. For instance with m=5, x=18145 and 127²=16129 enter 103336 by different final edges. Before m+5 there is no smaller arm at this landing, square or not.

## 24-post-run census

The two shifted comparison addresses in ordinary heights are 3q−s and q−s with q=3^(m−1)u. Use the [affine replay](https://github.com/eliottcassidy2000/math/blob/8035565532d7def45b5e5de430eb99a3d9073d6d/research/collatz-signed-adjacent-cooling-eighteen-step-bank.md), testing slope and ordinary-height equality at the representatives for the plus rail. For the minus rail reflect q↦−q mod 2^24; the affine slopes still match and equality remains literal. Two unequal slopes cannot accidentally agree for m≥26: the cleared differences of offsets are bounded by 2·3^24 while q≥3^25.

There are 36128 distinct successful (meeting time, main parity word) pairs. The exact minimum cleared height margin on the minus rail at m=26, u=1 is 2541597392870, over every main prefix up to these meetings. Hence all matching classes are pre-drop on both rails for m≥26: each main-prefix leading margin is positive at m=26 and increases with m, and the absolute carry term is independent of m. The whole second-cooling half is already covered at relative time 2, so every omitted odd dyadic class lies on the complementary one-cooling branch. Multiply every already certified class by 81 and every omitted class by 11, using CRT on the **original** u, not independence of orbit events.

Earliest success counts, in order at relative times 2 and 8–24:
```
4194304, 65536, 65536, 49152, 49152, 40960, 34816, 31744, 28672, 26880, 24832, 23168, 21792, 20592, 19560, 18712, 17966, 17266
```

```js
const H=24, stats=Array(H+1).fill(0), flags=new Set();
for(let q=1;q<2**H;q+=2){
  let a=3*q-1,b=q-1,A=3,B=1,word=0;
  for(let i=1;i<=H;i++){
    if(a%2){a=(3*a+1)/2;A*=3;word+=2**(i-1);}else a/=2;
    if(b%2){b=(3*b+1)/2;B*=3;}else b/=2;
    if(a===b&&A===B){stats[i]++;flags.add(i+":"+word);break;}
  }
}
let min=null;
for(const flag of flags){
  const [i,word]=flag.split(":").map(Number);
  let o=0n,c=0n;
  for(let j=1;j<=i;j++){
    if((word>>(j-1))&1){o++;c=3n*c+2n**BigInt(j-1);}
    const B=2n**BigInt(j),P=3n**o;
    const h=3n**26n*P-2n**26n*B-(c+B-P);
    if(min===null||h<min)min=h;
  }
}
const n=2**23, a=stats.reduce((a,b)=>a+b,0);
if(a!==4750640 || flags.size!==36128 || min!==2541597392870n ||
   81*a+11*(n-a)!==424819488) throw Error("certificate");
```

Archive pointers: [negative-shadow odd budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/negative-shadow-odd-budget-and-aliquot-factor-order.md) suggested keeping the sign in the affine offset, [first drop vs first join](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md) separates the height guard from the merge, and [primitive Gaussian sheets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-pythagorean-orientations-primitive-crt-sheets.md) suggests binding all congruences to one lift.

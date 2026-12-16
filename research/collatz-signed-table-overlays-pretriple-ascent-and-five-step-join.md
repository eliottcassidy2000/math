# Signed table overlays: a pre-triple ascent and a sharp five-step join

This extends the [weighted Ferrers certificate](https://github.com/eliottcassidy2000/math/blob/90a42c254c87205f2bf3a9586b19d21030b5ad59/research/collatz-ferrers-tournament-exact-descent-and-first-exit-envelope.md) and the [signed table common-quotient construction](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/research/ramanujan_signed_collatz_table_common_quotients.md). The point of departure is the [Gilbreath staircase separation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md): an address, a numerical crossing, and a future meeting are different certificates.

## A graph with literal table overlap

Use vertices 0 and (s,n) with n>0, s=±1. Each vertex has one outgoing *raw* arc under even n→n/2, odd n→3n+s. Its label is the folded multiplication table of modulus m=4n+s; 0 has mod 1 and a loop. These moduli are distinct, and the two rails exhaust odd moduli greater than 1. With k=(m−1)/2, the corner k² is 4^(-1) mod m. Its complementary representatives are n and 3n+s, the former smaller. The source parity tells whether to read the odd move or halve. The minus height rail starts 1→2→1 and 3→8→4→2. On the plus rail 1→4→2→1 has labels 5→17→9→5. Its alternate ink 4n−1 reads 3→15→7→3, but these cannot also be the plus rail's unique primary labels in this convention. This exhibits the cycle, not its uniqueness on the plus rail.

Put all folded tables on one nonnegative coordinate grid and keep the named integer product ab along with its reduction. There is a common *unwrapped* patch ab≤(min(m,m′)−1)/2 within the common coordinate range. The largest square with all products guaranteed unwrapped has radius floor(sqrt((min(m,m′)−1)/2)). Separately, the largest common congruence table is mod gcd(m,m′). Consecutive raw arcs have gcd 1 (even: 2m′=m+s; odd: m′=3m+2s), so quotient overlap and visual overlap cannot be conflated.

## The three tiles and a delayed first triple

For this section take the shortcut T_s: odd O(n)=(3n+s)/2, even E(n)=n/2. Every parity prefix ending in E and avoiding OOO has a unique parsing into E, OE, OOE, the three allowed tiles. Their actions are n/2, (3n+s)/4, (9n+5s)/8. This is the analogue of a [guarded Ferrers/Zeckendorf register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md): these are length 1,2,3 tiles, not ordinary Zeckendorf digits and not a tournament. Ledger updates for a tile of length l with a odds and carry c send (r,t,B) to (r+a,t+l,3^a B+2^t c); the signed iterate is (3^r n+s B)/2^t. Accounting at tile ends does not forget any possible first strict descent from n>1: before dropping below the seed, an O step increases (on the minus rail, all odd inputs then are at least 3). At a tile end first coefficient crossing reads 2^t>3^r, while actual descent reads (2^t−3^r)n>s B. Neither is a merge test.

Write A=OOE. A+5s acts by 9/8 on n+5s, i.e. A(n)+5s=9(n+5s)/8. The word A^R occurs exactly when 8^R divides n+5s: A requires n≡−5s mod 8, and 9 is a unit modulo 8. Write n=8^R u−5s. Then the height at the end is 9^R u−5s. It begins OOO iff its translate by s is zero mod 8, because along O the translate by s scales by 3/2. Equivalently u≡4 mod 8. Thus n=4·8^R−5s has its first triple at shortcut input time 3R, with no prior coefficient crossing **and no prior actual descent**. Every A endpoint increases and both internal steps increase for these seeds. The family has arbitrary ascent duration. This is a direct obstruction to any universal “cross before the first triple” claim, not a counterexample to Collatz.

Now sample the table at A boundaries. For a d-tile separation,
```
8^d m′ = 9^d m + 19s(9^d−8^d).
gcd(m,m′) = gcd(m,19(9^d−8^d)).
```
The adjacent A marks have exact common quotient either 1 or 19. Choose u≡4 mod 8 and 4·8^R u≡19s mod 19 by CRT (equivalently u≡0 mod 19). Then the same full mod-19 table is shared at every A boundary, for any R, even while the heights increase and the first triple approaches. This does not contradict the persistent-overlap descent result at *every odd return*: A hides an internal return. The mark is a clock on a sparsely sampled rail, not a descent energy.

## Two ascending branches, first same-time join exactly five steps later

Take two heights at the end of A^R. They are y=9^R u−5s. For any length-l word w with a odds and unsigned carry B, its endpoint numerator is congruent to s(B−5·3^a) modulo 9^R. A first same-time join of distinct trajectories must use different last parities, since each individual branch is injective. The mod-81 numerator sets for words ending E and O are disjoint at each length 1 through 4 (replay below). Thus if R≥2 no earlier join is possible. At length 5, mod 729 leaves exactly the pair EEEEE / EEEOO, so this is the unique five-step tail pair for R≥3. This is a finite-depth statement for this family of ascending prefixes. It does not constrain joins at different elapsed times.

That pair is realized for every R: take u_1=9u_2 and require 9^(R+1)u_2≡5s (mod 32). Then y_1=9y_2+40s, y_1≡0 mod 32 and y_2≡24s mod 32. The second congruence supplies exactly three E then two O. The outputs agree, but last input parities differ. For the plus rail R=2 take u_2=13, so the seeds are 7483 and 827. They rise through their shared OOE pattern to 9472 and 1048, then meet at 296 after five more shortcut steps (both first strictly descend on the first E of those tails). The two letters on the final edge identify a true merger, not the time of first descent.

There is also an exact clock for deliberately later joins. Compare E^(5+h) with E^(3+h)OO. Equality requires
```
9^R (u_1−9u_2) = 40s(2^h−1).
```
It is possible iff h is a multiple of ord_(9^R)(2)=2·3^(2R−1). For even h=2t the lifting identity is v_3(4^t−1)=1+v_3(t), and odd h never works. For sufficiency take u_1=9u_2+40s(2^h−1)/9^R and choose u_2 mod 2^(5+h) so y_1 is zero there. Then y_2/2^(3+h)≡3s mod 4, as needed for OO. Choose positive representatives arbitrarily large. Opposite final parities again certify the first same-time join. This wait law is an exact ternary-address rule for the specified pair of tails, not a claim that every later merger waits on that clock.

## Exact replay (JavaScript; BigInt)

```js
const ck=(x)=>{if(!x)throw Error("check failed")};
const mod=(a,b)=>(a%b+b)%b;
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const T=(x,s)=>(x&1n)?(3n*x+s)/2n:x/2n;
const run=(x,s,w)=>{for(const c of w){ck((x&1n)===BigInt(c));x=T(x,s)}return x};
const nums=(s,l)=>{let a=[[-5n*s,""]];for(let i=0;i<l;i++){const d=2n**BigInt(i);a=a.flatMap(([x,w])=>[[x,w+"0"],[3n*x+s*d,w+"1"]])}return a};
let joins=0, marks=0, forced=0, clock=0;
for(const s of [1n,-1n]){
  for(let R=1;R<=32;R++){
    const p=8n**BigInt(R),q=9n**BigInt(R);
    const u=Array.from({length:19},(_,j)=>4n+8n*BigInt(j)).find(v=>mod(4n*p*v-19n*s,19n)===0n);
    const x=p*u-5n*s; let z=x;
    for(let i=0;i<R;i++){
      const t=run(z,s,"110");ck(t>z);ck(gcd(4n*z+s,4n*t+s)===19n);
      z=t;marks++;
    }
    ck(z===q*u-5n*s);
    ck(run(z,s,"111")>z);
    const x0=4n*p-5n*s;
    ck(run(x0,s,"110".repeat(R)+"111")>x0);forced++;
    for(let v=1n;v<=96n;v++){
      if(mod(9n*q*v-5n*s,32n)!==0n)continue;
      const a=p*9n*v-5n*s,b=p*v-5n*s;
      let y=run(a,s,"110".repeat(R)),j=run(b,s,"110".repeat(R));
      for(let i=0;i<5;i++){ck(y!==j);y=T(y,s);j=T(j,s)}
      ck(y===j);joins++;
    }
  }
  for(const R of [2,3]){
    for(let l=1;l<=5;l++){
      const a=nums(s,l);
      const pairs=a.flatMap(([x,w])=>w.endsWith("0")?a.filter(([y,v])=>v.endsWith("1")&&mod(x-y,9n**BigInt(R))===0n).map(([,v])=>w+":"+v):[]);
      const expected=l<5?[]:R===2?["00000:00011","00000:10011"]:["00000:00011"];
      ck(JSON.stringify(pairs)===JSON.stringify(expected));
    }
  }
  for(let R=1;R<=4;R++){
    const q=9n**BigInt(R),h=2n*3n**BigInt(2*R-1);
    for(let j=0n;j<=2n*h;j++){
      ck((mod(2n**j-1n,q)===0n)===(j%h===0n));clock++;
    }
  }
}
console.log({forced,marks,joins,clock});
```

Expected counters: 64 forced triples, 1056 consecutive marked overlaps, 192 first joins, and 19688 finite odd-clock checks. Nothing here says every starting integer has an eligible descent, that every pair merges, or that the Collatz conjecture is proved.

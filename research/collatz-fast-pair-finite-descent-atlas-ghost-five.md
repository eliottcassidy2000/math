# A finite Collatz descent atlas for bounded double-rise runs

Use shortcut T(n)=n/2 on evens and (3n+1)/2 on odds. At odd entry, call a run of two odd steps followed by **exactly one** even step a fast pair F=110. A single odd step followed by an even is a singleton exit S=10; a double odd run followed by **at least two** evens is a slow-pair exit E=1100 (extra even steps only help). More extra even steps after S also only help. Use the [same-seed macro-edge guard](https://github.com/eliottcassidy2000/math/blob/f9091a44d83505bd3d821951c1844a04602b3194/research/collatz-marked-macro-edge-147-109-mirror.md) to avoid choosing a different lift between these packets.

**Theorem.** Every positive Collatz trajectory converges to 1 if eventually all odd runs have length at most two, at most two consecutive fast pairs precede each singleton exit, and at most four consecutive fast pairs precede each slow-pair exit. Equivalently, any nonconvergent trajectory must have infinitely many occurrences of at least one of: a run of three odds, a chain of at least three fast pairs ending in a singleton, or a chain of at least five fast pairs ending in a slow pair. This is a sufficient language restriction, not a claim that genuine trajectories satisfy it.

An infinite unbroken fast-pair chain cannot occur on the plus rail: F(n)=(9n+5)/8, so F sends n+5 to 9(n+5)/8. Exact repetition therefore requires 8^j|n+5 at depth j, impossible for any fixed positive seed. On the minus rail the same fast pair sends n−5 to 9(n−5)/8, and the fixed integer 5 is the genuine ghost cycle 5→7→10→5. This is the signed place where the apparent repeating tape becomes an actual orbit on one rail but not the other.

## Exact marks and exits

For a copies of F followed by the listed exit, the entire packet is one dyadic cylinder; the following is the least positive input and its actual landing. Later inputs on the same cylinder have larger strict descent margin because each of these completed transfers has linear coefficient less than one.

| fast pairs a | singleton S: seed→landing | slow pair E: seed→landing |
|---:|---:|---:|
| 0 | 1→1 | 3→2 |
| 1 | 11→10 | 59→38 |
| 2 | 123→118 | 507→362 |
| 3 | not needed | 4091→3278 |
| 4 | not needed | 32763→29522 |

The row 123→118 is the nearly neutral multiplier 243/256; the row 32763→29522 is 59049/65536. Thus partial rises and the additive carries are paid on the **same** original input, rather than declining a later unmarked representative. Both limits are sharp when only the minimal exit word is supplied: F³ S expands at every legal input (e.g. 1019→1090), and F⁵ E expands at every legal input (262139→265718). Extra even steps or later packets may restore descent; this sharpness is only for the named macro-edges.

Once a trajectory enters the stated language, it can be divided at the ends of the exits, keeping any surplus even steps after each exit. There are infinitely many exits unless an infinite fast rail survives, which is impossible; an infinite all-even tail is also impossible for a positive integer. Every packet drops below its marked start except the terminal cycle at 1. A strictly decreasing infinite chain of positive integers is impossible.

## Replay

```js
function packet(a,v){
 const w="110".repeat(a)+v;
 let A=1n,B=0n,H=1n;
 for(const b of w){if(b==="1"){A*=3n;B=3n*B+H}H*=2n}
 let r=1n;
 while((A*r+B)%H)r++;
 let n=r;
 for(const b of w){
   if(n%2n!==BigInt(b))throw Error("wrong cylinder");
   n=(b==="1"?3n*n+1n:n)/2n;
 }
 if(n!==(A*r+B)/H)throw Error("wrong landing");
 return [String(r),String(n),A<H];
}
for(const v of ["10","1100"]){
 const max=v==="10"?2:4;
 for(let a=0;a<=max;a++){
   const [r,n,contract]=packet(a,v);
   if(!contract||!(BigInt(n)<BigInt(r)||(r==="1"&&n==="1")))throw Error("not a descent");
 }
 const [r,n,contract]=packet(max+1,v);
 if(contract||BigInt(n)<=BigInt(r))throw Error("not sharp");
}
```

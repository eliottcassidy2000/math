# Two cubic-dead prime windows with common slope and phase through 13

[Hardy's cubic-dead pair](https://github.com/eliottcassidy2000/math/blob/0c874c189df383d4d6a4178c159fa11908980d01/research/hardy-gilbreath-balanced-cubic-trade-and-pascal-quotient.md) supplies literal binary outputs 101 and 000 with identical three shadows and all cubic moments at either slope 4 or slope 7. This note finds the first possible **common-wheel slope** for these particular charts, and gives an unconditional pair sharing that slope and its starting phase through 13. The charts and their moment identities are unchanged.

Use a zero-based index i. The two offset sets before adding the root are 2(si+r_i) for
```
r_A = (0,−1,1,1,3,2)
r_B = (0,2,1,3,2,4).
```
An odd common starting phase is one that avoids divisibility for the union of these sets. For p=3,5,7 the exact common root residues, indexed by s mod p, are
```
p=3   ∅ | {2} | ∅
p=5   ∅ | ∅ | {4} | {3,4} | ∅
p=7   {4} | {4,5} | {2} | {2,6} | ∅ | {1,4} | {1,3}
```
This follows by subtracting the union of the offsets from the full residue set. Thus the simultaneous slope classes are s≡7 or 13 mod 15, with s≠4 mod 7, giving 12 classes mod 105. The older slope 4 is individually admissible but cannot have one common root phase. The smallest slope meeting the joint test is **7**, where the one common phase modulo 210 is **179**. Larger primes do not force any additional slope exclusions: the two required lists have at least two common addresses (indices 0 and 2), so their union has at most 10 offsets and does not exhaust any prime ≥11. If one requires an actual common phase through 11 or 13 rather than mere existence, those primes still restrict the choice of starting class.

## Unconditional pair

Both starts are **16139 modulo 30030** and both drifts are 7 in half-offset units. The two complete prime lists are
```
A: 1686651089, 1686651101, 1686651119, 1686651133, 1686651151, 1686651163   target 101
B: 172027979, 172027997, 172028009, 172028027, 172028039, 172028057   target 000
```
Their starts differ by 50437 times 30030. Trial division checks every integer in both closed intervals. Reconstructing the board from the two charts gives exactly the original cancelling trade F(1−x²y). Thus the distinction survives a fixed drift, fixed scale, and common starting phase through every prime ≤13 without requiring any unresolved prime-distribution theorem. The equality is of the **start phase**, not of the per-site residue vector.

## Conditional joint placement with prescribed separation

For any finite wheel extend its modulus to include the primes ≤11. Fix any sufficiently large positive separation D divisible by that enlarged modulus (in particular D>78), and place pattern B starting at x+D. For primes ≤11 the shifted required residues agree with those in the joint wheel at slope 7, which has an avoiding root. For primes >11 the at most 12 marked forms cannot cover all residues. Thus for any admissible starting phase on the chosen wheel the two required patterns are jointly admissible. Use a distinct fresh prime bigger than D+78 for each omitted odd candidate in either of the two disjoint intervals, forcing that candidate composite by CRT. Each forced residue leaves all twelve required forms nonzero at its guard. After combining with the starting phase, Dickson's conjecture yields arbitrarily many placements with **this same separation D**. This is stronger than separately finding each pattern with an allowed common phase, but remains conditional. It has no implication for the leading Gilbreath column.

## Verification

```js
const U=[[0,-1,1,1,3,2],[0,2,1,3,2,4]];
const offsets=(s,v)=>v.map((a,i)=>2*(s*i+a));
const phases=(p,s)=>Array.from({length:p},(_,x)=>x)
 .filter(x=>U.every(v=>offsets(s,v).every(o=>(x+o)%p!==0)));
for(const p of [3,5,7]) console.log(p,Array.from({length:p},(_,s)=>phases(p,s)));
function trial(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
const prove=(s,O)=>{let a=[];for(let q=s;q<=s+O.at(-1);q++)if(trial(q))a.push(q);if(JSON.stringify(a)!==JSON.stringify(O.map(o=>s+o)))throw Error("window");return a;}
const roots=[1686651089,172027979];
for(let i=0;i<2;i++){
 const P=prove(roots[i],offsets(7,U[i]));
 if(roots[i]%30030!==16139)throw Error('phase');
 let row=P.map(t=>(t-P[0])/2);
 for(let d=0;d<3;d++)row=row.slice(1).map((v,j)=>Math.abs(v-row[j]));
 if(row.join('')!==['101','000'][i])throw Error('literal row');
}
```

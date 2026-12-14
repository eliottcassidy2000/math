# The exact largest-gap threshold for minimal-width prime residue collisions

**Proved lower bound, unconditional sharp examples, conditional all precisions.** Take two ordered five-prime windows, all primes >5, with matching residues mod M=2^k, k≥3. Write their four positive half-gaps in the usual units. Suppose both penultimate rows lie in {0,2}², and one apex is 0 while the other is 2. Then the largest half-gap across both windows is at least
```text
M/2+1 if k is even, and M/2+2 if k is odd.
```
This is for **all** such pairs, not just pairs differing at one end. The bound is attained by actual consecutive-prime pairs for M=8,16,32,64. Admissible one-end templates attain it for every k; consecutive-prime realizations at every k follow **conditionally on Dickson**. None is at the prime-3 apex. The point complements the [minimum-width result](https://github.com/eliottcassidy2000/math/commit/4d9b19e6e942f69c69c9c9091655beb768c294bc) by optimizing the maximum gap at that width.

## Why the extra unit is needed

Put M=4s. Matching ordered prime residues imply coordinatewise half-gap agreement mod 2s. If every half-gap is ≤2s, the words are identical. If the common upper bound is 2s+1, every changed half-gap is swapped between 1 and 2s+1.

At least one of the two penultimate slots must change from 0 to 2 or vice versa. Restrict to its three raw gaps (a,b,c). A first-row adjacent absolute difference stays unchanged if both or neither of its inputs swap, and is reflected v↦2s−v if exactly one swaps, since the other input lies in [1,2s+1]. For a penultimate slot to change, exactly one of its two first-row distances must be reflected. Indeed reflecting both or neither preserves their distance. In the word with penultimate 0 the first distances are both h; in the other word the new difference is |2s−2h|=2. Thus h=s±1. The two outer raw gaps have different swap statuses; reverse this triple if needed so only the first of the *outer* gaps swaps. The middle cannot also swap: then the first distance would be either 0 or 2s, not s±1 (s≥2). Hence b,c are actually common, and the two initial possibilities 1,2s+1 force b=s or s+2 by their distance conditions.

When k is odd, s=2^(k−2)≡2 mod 3. Relative to the second of the four prime sites, read positions in half-gap units, which is an invertible scaling mod 3. The common suffix residues are {0,b,b+c}. The first-site possibilities contribute −1 and −(2s+1), which are the two distinct nonzero residues. If the common suffix used either of those nonzero residues, one of the two shapes would cover all three residues. As the actual sites are primes >3, neither can do so. Thus b≡0 mod 3, in contradiction to b=s or s+2. The obstruction is already local to the three-gap comparison whose penultimate value changes.

## Attaining the bound

When k is odd take
```text
(2, s+1, 2s, s+1),   (2s+2, s+1, 2s, s+1).
```
When k is even take
```text
(1, s+2, 3, d),     (2s+1, s+2, 3, d),
d=s+4 if s≡1 mod 5, and d=s+2 if s≡4 mod 5.
```
These are the only possibilities for s mod 5 when k is even. The first differences in the odd-k pair are (s−1,s−1,s−1) and (s+1,s−1,s−1). In the even-k pair they are (s+1,s−1,d−3) and (s−1,s−1,d−3), with d−3∈{s−1,s+1}. These force one apex of each kind, with penultimate cap. Just one odd comparison flips direction, at the very first comparison; all later differences are even. The maximal half-gap is the displayed bound.

Each tuple is admissible. Testing the five sites in cumulative half-gap units is enough for odd primes. Relative to the second site the odd-k common suffix lies in {0,1} mod 3, and both possible first sites also do; for even k all common suffix residues mod 3 are in {0,2}, and both first-site residues are there. For 5, when k is odd and s=2 or 3 mod 5 the common suffix uses at most three residues, so adding one first site leaves a missing residue. When k is even and s=1 mod 5 the suffix lies in {0,1,3}; when s=4 it lies in {0,1,4}. Again adding one site cannot cover all five. Odd primes ≥7 see only five sites, and the original physical offsets are even. To preserve any shared odd start residue modulo M, apply the [CRT isolation and Dickson argument](https://github.com/eliottcassidy2000/math/commit/4d9b19e6e942f69c69c9c9091655beb768c294bc) separately to each shape: auxiliary primes larger than the tuple diameter force every unwanted site composite and leave the five forms admissible, and the mod-M constraint only fixes a legal odd class. This is conditional only for arbitrary precision, not for the literal pairs below.

## Actual witnesses and replay

```text
M     starts                  two half-gap tapes              maximum
8     349,12941              (2,3,4,3), (6,3,4,3)             6
16    27239,68023            (1,6,3,6), (9,6,3,6)             9
32    8799529,26029673       (2,9,18,7), (18,9,18,7)          18
64    189218969,88027801     (1,18,3,20), (33,18,3,20)        33
```

The replay reconstructs all sites, checks every intervening integer for primality, and checks every folded row. The transfer keeps the residue word and local cap, but loses the sign of the first comparison. The mod-3 argument shows that arbitrarily small gap budgets cannot realize that lost bit even where the fold template alone allows it.

```js
const prime=n=>{if(n<2||n%2===0)return n===2;for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;return true;};
const sites=(s,a)=>[s,...a.map(x=>s+=2*x)];
const chart=a=>{const out=[a];while(a.length>1){a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));out.push(a);}return out;};
const pen=a=>chart(a).at(-2), apex=a=>chart(a).at(-1)[0];
const admitted=a=>[3,5].every(p=>new Set(sites(0,a).map(z=>z%p)).size<p);
function check(M,a,b){
 if(a.some((x,i)=>((x-b[i])*2)%M!==0)||!admitted(a)||!admitted(b))throw [M,a,b];
 if(!pen(a).concat(pen(b)).every(x=>x===0||x===2)||apex(a)+apex(b)!==2)throw [M,a,b];
 if(Math.max(...a,...b)!==M/2+(Math.log2(M)%2?2:1))throw [M,a,b];
}
const witnesses=[
 [8,349,12941,[2,3,4,3],[6,3,4,3]],
 [16,27239,68023,[1,6,3,6],[9,6,3,6]],
 [32,8799529,26029673,[2,9,18,7],[18,9,18,7]],
 [64,189218969,88027801,[1,18,3,20],[33,18,3,20]]
];
for(const [M,x,y,a,b] of witnesses){check(M,a,b);const ps=sites(x,a),qs=sites(y,b);
 if(ps.some((p,i)=>p%M!==qs[i]%M))throw [ps,qs];
 for(const s of [ps,qs]){const scan=[];for(let n=s[0];n<=s.at(-1);n++)if(prime(n))scan.push(n);
 if(String(scan)!==String(s))throw [s,scan];}
}
for(let k=3;k<=30;k++){
 const M=2**k,s=M/4;
 if(k%2)check(M,[2,s+1,2*s,s+1],[2*s+2,s+1,2*s,s+1]);
 else {const d=s+(s%5===1?4:2);check(M,[1,s+2,3,d],[2*s+1,s+2,3,d]);}
}
console.log(witnesses.map(([M,x,y,a,b])=>[M,sites(x,a),sites(y,b)]));
```

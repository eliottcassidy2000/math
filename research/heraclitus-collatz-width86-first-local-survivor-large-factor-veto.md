# The first width-86 screen survivor fails at two larger factor primes

This is **not** a width-86 exclusion theorem. On the 52 completed landing-4 shards in this checkpoint (of 4,065), 612,628 coefficient records were independently replayed. Of 1,506 reaching the full linked test, one survived the existing bank, whose ordinary prime ceiling is 30,000, and the completed part of that screen. The tape is ruled out without making any assumptions about the remaining 4,013 shards. The [whole-ascent result through 85](https://github.com/eliottcassidy2000/math/blob/fe54e95aea30920b2b6b5a7954264ea3ce615d2f/research/heraclitus_collatz_third_square_join_exclusion_85_whole_initial_ascent.md) and the genuine fixed (32,32) pair are unchanged.

The named reverse tape, from the landing outward, is
```
00111010111111100010110110110110001101111110101111111111000011101100111111100011001011
```
It has length ℓ=86 and h=56 odd inverses. At j=4 the normalized raw-square expression of the [marked-prefix engine](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md) is
`((ca/16)B+co)/H`, with H=3^h, ca=27(2^ℓ+3^h), co=c−7H, and B the integer starting parameter of the Pell family. Here ca=16219409908032813718657083195 and co=−15959844311755131056177425404. If p is an odd prime divisor of ca other than 3, any such square must reduce to co/H mod p for every permissible B.

The exact factorization is
```
2^86+3^56 = 5·13·797·4049·6529·2231461·196569377.
```
At each of **2,231,461** and **196,569,377**, the nonzero residue H·co has Legendre symbol −1. Since H² is a unit square, co/H is also nonsquare. Either factor independently rejects the tape across all rungs before any Pell-orbit test. Lower divisor primes 5,13,797,4049,6529 do not give this veto. For this tape the larger divisor marks therefore matter; the next shard results must still be computed.

Coefficient snapshot SHA-256: `d7e14e835e90077bfe2be4193a0868db338b2738ee3f907c4531fbbf03db26d7`. The first 44 shards had 534,444 records and 1,305 linked tests with zero screen survivors; the eight newly replayed shards had 78,184 records and 201 linked tests with the sole tape above. Length 86 remains unresolved outside this checkpoint.

```js
const w="00111010111111100010110110110110001101111110101111111111000011101100111111100011001011";
let c=-14n,h=0,L=1;
for(const b of w.slice(1)){c*=2n;if(b==="1"){c-=3n**BigInt(h);h++;}L++;}
const H=3n**BigInt(h),a=27n*(2n**BigInt(L)+H),co=c-7n*H;
if(L!==86||h!==56||a!==16219409908032813718657083195n||co!==-15959844311755131056177425404n)throw Error("tape");
function prime(p){for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return p>1n;}
function modpow(a,b,p){let x=1n;a=(a%p+p)%p;for(;b;b>>=1n,a=a*a%p)if(b&1n)x=x*a%p;return x;}
const factors=[5n,13n,797n,4049n,6529n,2231461n,196569377n];
if(!factors.every(prime)||factors.reduce((x,y)=>x*y,1n)!==2n**86n+3n**56n)throw Error("factorization");
for(const p of factors.slice(-2)){if(a%p!==0n||modpow(H*co,(p-1n)/2n,p)!==p-1n)throw Error("veto");}
console.log("both large-prime vetoes checked");
```

## Dec 17, 20:37 UTC checkpoint

Ninety-four of the 4,065 disjoint width-86 prefixes are complete. Since the initial 52-prefix receipt, two disjoint additions contribute respectively 244,556 rows with 527 full linked checks, and 166,335 rows with 372 full linked checks. Neither batch left an open tape after the linked test and the additional two-factor veto in this note. Independent replay checked the two new row files (their SHA-256 digests are `08bb5755fd3103f5723181fe4913ab427ab3e1b30bb94d399681e95a18dcf526` and `ec59947546d6a35142572698d7eb1e4fbe6acc5fb99f2027f46ee2e758a19470`). The cumulative receipt is 1,023,519 rows and 2,405 full linked checks. This is not the full width-86 exclusion. It does not change the already certified width-85 result or remove the known genuine pair.

## Dec 17, 21:07 UTC checkpoint

99 of 4,065 prefixes are complete. The five new disjoint shards contain 49,631 rows and 109 full linked checks, with no remaining survivors within these shards. Independent replay gives SHA-256 `50c3fb707ec18382538e1d2c869601409f9cdd5c6b7e461a783c2f603b59b7cf` for the added row file. Cumulative checked: 1,073,150 rows and 2,514 full linked checks; width 86 is still open.

## Dec 17, 21:37 UTC checkpoint

106 of 4,065 prefixes are complete. Seven additional disjoint shards contribute 70,262 rows and 132 full linked tests, with zero unresolved in these shards. Independent coefficient replay recorded SHA-256 `88e33a660065d90ed909a6deb194d837b4b94494b1be49033df1bb14fa54c40e`. The large factor-prime vetoes reject 1,336 rows at 2,231,461 and 638 at 196,569,377 in this addition. Cumulative: 1,143,412 rows and 2,646 full linked tests. Width 86 remains open beyond the completed shards.

## Dec 17, 22:07 UTC checkpoint

122 of 4,065 prefixes are complete. The 16 additional disjoint shards contain 164,533 rows and 411 full linked checks, with zero unresolved in those shards. Independent coefficient replay gives SHA-256 `c227e819633dfdd6ab73dd1dcdd9fc079926254b372c1764ebaeb0fb5ca0a2f0`. This batch records 2,993 and 1,453 vetoes at 2,231,461 and 196,569,377, respectively. Cumulative: 1,307,945 rows and 3,057 full linked checks. The width-85 exclusion and genuine pair are unchanged, and no width-86 conclusion is made outside the completed prefixes.

## Dec 17, 22:37 UTC checkpoint

137 of the 4,065 prefixes are complete. The 15 newly snapshotted shards contain 155,315 coefficient rows, including 376 that required the full linked check; none remains unresolved after the linked and large-factor vetoes. An independent coefficient replay checked the added file, SHA-256 `a65848093eaa8bd8348cafc57aa70308f7411a55469f76fde52ef3f0f6bbef09`. Cumulative: 1,463,260 rows and 3,433 full linked checks. This does not close width 86 or change the previously verified genuine pair.

## Dec 17, 23:07 UTC checkpoint

153 of the 4,065 prefixes are complete. The 16 new disjoint shards contribute 167,785 coefficient rows and 392 full linked tests, with zero unresolved in the completed shards. Independent coefficient replay gives SHA-256 `387d79044b531d5216d8414cc4e03bd89d25777161e167ffc2b36454b0fa2fa8`. This brings the cumulative totals to 1,631,045 rows and 3,825 full linked tests. Width 86 remains open outside these prefixes; the previously verified pair is unchanged.

## Dec 17, 23:37 UTC checkpoint

173 of the 4,065 prefixes are complete. The 20 new disjoint shards contribute 208,912 coefficient rows and 493 full linked tests, with zero unresolved in the completed shards. Independent coefficient replay gives SHA-256 `caed5340f6c74c0aafa030fccff71456050ea8873d4d7b7648426af2b1bd7963`. This brings the cumulative totals to 1,839,957 rows and 4,318 full linked tests. Width 86 remains open outside the completed prefixes; the previously verified pair is unchanged.

## Dec 18, 00:07 UTC checkpoint

185 of 4,065 prefixes are complete. The 12 additional disjoint shards contain 126,005 coefficient rows, including 311 full linked checks, with zero unresolved. The independent coefficient replay gives SHA-256 `789d36970c6ea9c806905423d0e06af603fdb6b265307d48b37cdc8aba7147e6`. Cumulative: 1,965,962 rows and 4,629 full linked tests. Width 86 remains open outside the checked prefixes and the genuine pair is unchanged.

## Dec 18, 00:37 UTC checkpoint: a second named tape is excluded

202 of the 4,065 prefixes are complete. The 17 new disjoint shards contribute 178,111 coefficient rows and 429 tests that reached the linked screen, whose one remaining tape is
```
00111010111111100010110110110110001001111101111101011110010111111000110111111001111000
```
At landing 4 this has h=55, c=−4656622213521357205512144600, ca=6799152513540324048813875817 and co=−5877766690585198459010338149. The divisor
```
Q = 1875417580441681597
2^86+3^55 = 7·19182049·Q
```
gives Jacobi(H·co,Q)=−1 for H=3^55. This suffices to exclude the tape independently of any primality claim about Q: a unit square modulo an odd integer has Jacobi symbol +1, and dividing by H instead of multiplying by H changes the argument by a unit square. Neither 7 nor 19182049 detects this tape. The following short exact check does not need the Pell orbit.

```js
const w="00111010111111100010110110110110001001111101111101011110010111111000110111111001111000";
let c=-14n,h=0n;
for(const b of w.slice(1)){c*=2n;if(b==="1"){c-=3n**h;h++;}}
const H=3n**h,Q=1875417580441681597n,co=c-7n*H,T=2n**BigInt(w.length)+H;
function jac(a,n){
 a=(a%n+n)%n; let s=1;
 while(a){
  while(!(a&1n)){a/=2n;if(n%8n===3n||n%8n===5n)s=-s;}
  [a,n]=[n,a];if(a%4n===3n&&n%4n===3n)s=-s;a%=n;
 }
 return n===1n?s:0;
}
if(w.length!==86||h!==55n||T!==7n*19182049n*Q||co!==-5877766690585198459010338149n||
   jac(H*co,Q)!==-1||jac(H*co,7n)!==1||jac(H*co,19182049n)!==1)throw Error("veto");
```

Independent coefficient replay SHA-256: `70dd18418e86e543da58cc9c77bb486985a3abfabcf9b4ab9ef1b271e555265f`. Cumulative: 2,144,073 rows and 5,058 full linked checks, no unresolved tape in these 202 prefixes after the extra divisor test. Width 86 remains open outside them; the known genuine pair is unchanged.

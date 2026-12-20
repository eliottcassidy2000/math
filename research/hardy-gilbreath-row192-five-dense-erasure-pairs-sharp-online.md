# Five dense two-erasure pairs: sharp zero-delay recovery at row 192

For the 8,388,608-half-gap coarse fixture starting at 3, take the five pairs of erased tests given by the semiprime clauses in [Shannon's complete adjacent row-174 census](https://github.com/eliottcassidy2000/math/blob/d1658baa57e2caf4e1f15d1dc139361e244b0c45/research/shannon-gilbreath-eight-million-adjacent-balanced-witness-census-eight-lower.md):
```
{3,6943751}, {11,1893757}, {61,341501}, {5897,15887}, {809,151007}.
```
Keeping all other prime tests, the worst over these five pairs has sharp binary depth **192**, even online, with no lookahead or endpoint input. This also gives an unconditional finite *lower* bound of 192 for the dense model tolerating **any** pair of erased tests. The upper is **not** claimed for arbitrary pairs.

In fact the upper handles a larger language: allow every proper odd prime power, and simultaneously all mixed products with prime factors among one of the five named pairs. Products are allowed independently at different locations. Under the sieve ceiling of 190,000,000 the only additional values are
```
20,831,253  62,493,759  187,481,277
20,831,327  20,831,561   93,685,639  122,164,663
```
The 187-million value cannot actually be reached; retaining it changes nothing. All reachable layers have at most two positions and at most two appends since the last singleton. The final endpoint is forced to 148,948,157. There are 79 two-choice closed blocks and no larger block choice set; the full enlarged language has exactly 2^79 final tapes. The forward scan includes tails that later die.

## Sharpness and source of the delay

The adjacent edit at zero-based gap indices 1,319,937 and 1,319,938 changes (15,9) to (17,7). The unchanged endpoints are 20,831,219 and 20,831,267; only the intermediate candidate changes, from 20,831,249 to 20,831,253 = 3·6,943,751. Trial division confirms 6,943,751 is prime. Thus this tape is permitted when those two tests are lost, and retains the actual final endpoint. At row 191 the affected cells at starts 1,319,777–1,319,779 are still nonbinary. The first row that merges with the reference is 192. Since an entirely binary row has only binary descendants, row 191 disproves every earlier universal deadline.

For comparison, the oft-used {5897,15887} witness at 93,685,639 itself dies at row 191, one earlier. The last adjacent obstruction for arbitrary two-test erasure changes location when the deadline is extended; the dominant row-174 ancestor need not control the final deadline.

## Why the finite online check covers all histories

Use [Erdős's zero-delay row-174 certificate](https://github.com/eliottcassidy2000/math/blob/8f1104324e219c1c00a11b5f28012a0d5bfa43cf/research/erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md) under Q={3,5,7,11,13,61,809,5897}; it gives a binary row 192 under the same tests. The enlarged language violates Q at only 13 reachable position/append pairs. Away from their collars, replace every Q-violating closed block by the actual block with the same endpoints. This retains the last 193 gap values (the cone for the new row-192 cell) and yields a Q-compatible prefix. To cover the collars, use [Neményi's exact online block enumeration](https://github.com/eliottcassidy2000/math/blob/9fa4e53a97c2ba71090e1215384f19adb7c8396b/research/nemenyi-row174-all-prime-powers-zero-delay.md): independently vary all overlapping closed blocks and keep every currently open ending. Include all stops with a row-192 cell from each offending append through 195 more appends. This is conservative, since a block closes at most two appends after any open layer. There are **1,793 stops and 4,429 exact windows**, with zero failures; the largest stop has 16 windows. Because the prefix fixes every earlier input to that cell, computing each new right-ending cell suffices for the entire row.

## Reproduce the extension

Start with the functions `primePowerTape`, `powerStats`, `allPowerBlocks`, and `allPowerOnline` in the linked Neményi replay; omit its final calls. Make these replacements:
- Replace `const D=174,groups=[];` by `const D=192,groups=[];`.
- In `allPowerOnline`, replace `D=174,Q=` by `D=192,Q=`; retain the same prime panel Q. The bound of two open appends still passes unchanged. Replace `j+1+D+3` by `j+1+D+powerOpen+1`, with `let powerOpen` declared outside that function.
- Leave both block-size assertions unchanged; they pass here.

Then run:
```js
let powerOpen;
const F=primePowerTape(),mixed=[];
const pairs=[[3,6943751],[11,1893757],[61,341501],[5897,15887],[809,151007]];
for(const [p,q] of pairs)
 for(let u=p;u*q<2*F.S.length;u*=p)
  for(let v=q;u*v<2*F.S.length;v*=q){
   if(F.S[(u*v)>>1]===0)throw Error("unexpected prime");
   F.S[(u*v)>>1]=2;mixed.push(u*v);
  }
const st=powerStats(F,true);powerOpen=st.maxLen;
const b=allPowerBlocks(F),o=allPowerOnline(F,b.alts);
if(st.term.join()!=="148948157"||powerOpen!==2||st.width!==2||b.blocks!==79||
   b.maxOpts!==1||b.bad.length||o.danger.length!==13||o.targets!==1793||
   o.cases!==4429||o.maxCases!==16||o.failures.length)throw Error(JSON.stringify({st,o}));
const i=1319937,k=i-192,x=F.raw.slice(k,i+2+192);
if(F.P[i]+2*(x[192]+2)!==20831253||x[192]!==15||x[193]!==9)throw Error("witness");
x[192]+=2;x[193]-=2;
for(let d=0;d<191;d++)for(let j=0;j<x.length-d-1;j++)x[j]=Math.abs(x[j]-x[j+1]);
for(let j=1319777;j<=1319779;j++)if(x[j-k]<=1)throw Error("row-191 witness");
```

This is a finite test on actual coarse bands, with admissible composite positions introduced by erasure. It does not extend the prime-gap theorem or prove unbounded renewal.

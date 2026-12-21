# Complete genuine three-shore literal binary language on actual consecutive primes (six cells)

Strengthens [Shannon's two-shore literal collapse](https://github.com/eliottcassidy2000/math/blob/771f1b630a9e30f100b9d0b35d548177e82f97e0/research/shannon-gilbreath-two-shore-exact-binary-depth-three-language.md) and [actual two-shore ternary language](https://github.com/eliottcassidy2000/math/blob/07a04b4becdac2ac13621e52c39e686ed5420fae/research/shannon-gilbreath-actual-full-31-ternary-carrier-words.md). Here **all 64 six-bit literal depth-three words are realized by actual consecutive-prime blocks with a genuine three-shore raw carrier**. No block has any two-shore affine representation, even when the slope is allowed to be real.

Use nine consecutive odd primes p_i with half-offsets
```
(p_i−p_0)/2 = Mi+c(b_i−b_0), b_i∈{0,1,2}, M>2c>0.
```
All three b values occur. First row is positive; second row is c·|Δ²b|. The third row is binary in {0,c} exactly when adjacent absolute curvatures differ by at most one. Once a binary row appears, all further rows remain literal XOR. The binary target's scale c is fixed on each block, with 33 witnesses at c=1, 29 at c=2 and two at c=3.

The three-shore condition is genuinely stronger than permitting a ternary alphabet: for every witness, every affine real slope has at least three residual values. If there were two, two of the nine residuals would agree, forcing a rational slope (x_j−x_i)/(j−i). Check the 36 pair-induced slopes exactly by multiplying by j−i, no floating point.

A direct segmented scan through 600,000,000, plus a targeted CRT scan, delivered the final two patterns. The all-zero six-cell row is particularly instructive: unlike the original binary-carrier row-two zero run, its row-two curvature is a **nonzero constant**. It is not a long prime arithmetic progression: the nine successive primes have alternating gap sizes 12,18,24. The last zero target uses the signed second-difference cancellations of the third shore.

## All 64 certificates

Columns are target word, first prime, slope M, scale c, and raw ternary word. Every prime site is reconstructed exactly by the formula above.
```
000000 11068830010009 9 3 221122110
000001 677 4 1 100112210
000010 13167709 5 2 001122121
000011 2839069 9 3 221122100
000100 30982621 5 1 221100220
000101 144397849 5 1 122112120
000110 1704931 5 1 122110110
000111 415952379301 5 2 211221220
001000 14473709 4 1 022001122
001001 15039463 4 1 011220021
001010 4573693 5 2 112212110
001011 17964581 4 1 001101002
001100 41233817 10 1 001101122
001101 1704943 5 1 221101101
001110 379123 5 2 112212200
001111 710443 5 1 200221220
010000 164379227 5 2 101001122
010001 22293353 7 1 220011220
010010 216560063 7 1 220011010
010011 22819553 4 1 112200212
010100 2301199 5 1 110022112
010101 4573703 5 2 122121101
010110 34520951 5 2 212112110
010111 4893667 5 2 211010221
011000 6072301 5 2 211011221
011001 9246847 5 1 011011002
011010 16076213 4 1 211011010
011011 32310521 5 1 211011211
011100 11689103 5 2 102122002
011101 10655207 5 2 102122001
011110 103362131 5 1 121200101
011111 18962989 5 1 122120010
100000 4640981 5 1 212211001
100001 7746047 5 2 200112210
100010 192631121 5 2 200112200
100011 40484533 5 2 102200212
100100 69881281 5 1 120022110
100101 3471359 5 1 121100221
100110 2758037 5 1 022110110
100111 13517863 5 2 102200100
101000 17582393 4 1 110100112
101001 10665719 5 1 100221121
101010 2099299 7 2 101121201
101011 3703901 5 1 201011011
101100 2272483 5 2 110102200
101101 8232493 4 1 121121101
101110 2407507 5 2 210010220
101111 2301779 5 1 100221200
110000 4640971 5 1 221221100
110001 11708581 5 1 112110010
110010 10484129 4 1 112112200
110011 11255831 5 2 212200212
110100 14848787 5 2 212200110
110101 27416009 4 1 112110100
110110 28723813 5 2 112112110
110111 51797 5 2 212200100
111000 60817331 5 2 200100112
111001 11255813 5 2 021220021
111010 13867753 5 2 100212112
111011 51787 5 2 221220010
111100 123075049 5 2 002122002
111101 51769 5 2 022122001
111110 19044457 5 2 102212200
111111 20671879 4 1 200102210
```

Two final marked witnesses:
* 000111: root 415952379301, M5,c2,b=211221220. The root is 2461+30030·13851228. The wheel through13 leaves just four odd holes (offsets12,18,28,42), their respective factors 1409,2663,19,149 establish their compositeness.
* 000000: root 11068830010009, M9,c3,b=221122110. Root is 77264959+223092870·49615, wheel through23. The nine surviving odd holes (offsets10,28,52,70,78,84,88,94,100) have factors 41,101,73,29,67,251,569,463,1709.

These are independent finite certificates; every required prime was checked by full trial division, not just probable primality. Across the 64 witness intervals, exactly 5,198 integer sites are certified; 238,705 possible prime trial divisors up to floor sqrt(11068830010141) = 3,326,985 suffice for all.

## Trial-division replay

```js
const rows=`000000 11068830010009 9 3 221122110
000001 677 4 1 100112210
000010 13167709 5 2 001122121
000011 2839069 9 3 221122100
000100 30982621 5 1 221100220
000101 144397849 5 1 122112120
000110 1704931 5 1 122110110
000111 415952379301 5 2 211221220
001000 14473709 4 1 022001122
001001 15039463 4 1 011220021
001010 4573693 5 2 112212110
001011 17964581 4 1 001101002
001100 41233817 10 1 001101122
001101 1704943 5 1 221101101
001110 379123 5 2 112212200
001111 710443 5 1 200221220
010000 164379227 5 2 101001122
010001 22293353 7 1 220011220
010010 216560063 7 1 220011010
010011 22819553 4 1 112200212
010100 2301199 5 1 110022112
010101 4573703 5 2 122121101
010110 34520951 5 2 212112110
010111 4893667 5 2 211010221
011000 6072301 5 2 211011221
011001 9246847 5 1 011011002
011010 16076213 4 1 211011010
011011 32310521 5 1 211011211
011100 11689103 5 2 102122002
011101 10655207 5 2 102122001
011110 103362131 5 1 121200101
011111 18962989 5 1 122120010
100000 4640981 5 1 212211001
100001 7746047 5 2 200112210
100010 192631121 5 2 200112200
100011 40484533 5 2 102200212
100100 69881281 5 1 120022110
100101 3471359 5 1 121100221
100110 2758037 5 1 022110110
100111 13517863 5 2 102200100
101000 17582393 4 1 110100112
101001 10665719 5 1 100221121
101010 2099299 7 2 101121201
101011 3703901 5 1 201011011
101100 2272483 5 2 110102200
101101 8232493 4 1 121121101
101110 2407507 5 2 210010220
101111 2301779 5 1 100221200
110000 4640971 5 1 221221100
110001 11708581 5 1 112110010
110010 10484129 4 1 112112200
110011 11255831 5 2 212200212
110100 14848787 5 2 212200110
110101 27416009 4 1 112110100
110110 28723813 5 2 112112110
110111 51797 5 2 212200100
111000 60817331 5 2 200100112
111001 11255813 5 2 021220021
111010 13867753 5 2 100212112
111011 51787 5 2 221220010
111100 123075049 5 2 002122002
111101 51769 5 2 022122001
111110 19044457 5 2 102212200
111111 20671879 4 1 200102210`.trim().split("\n").map(s=>s.split(" "));
let all=rows.map(([k,p,M,c,b])=>{p=+p;M=+M;c=+c;b=[...b].map(Number);return {k,M,c,b,P:b.map((v,i)=>p+2*(M*i+c*(v-b[0])))}});
let limit=Math.floor(Math.sqrt(Math.max(...all.map(w=>w.P.at(-1))))),A=new Uint8Array(limit+1),ps=[];
for(let p=2;p<=limit;p++)if(!A[p]){ps.push(p);if(p*p<=limit)for(let j=p*p;j<=limit;j+=p)A[j]=1}
function factor(n){for(let p of ps){if(p*p>n)return 0;if(n%p===0)return p}return 0}
let sites=0;for(let {k,M,c,b,P} of all){
 if(M<=2*c||new Set(b).size!==3)throw Error("carrier");
 let S=new Set(P);for(let p=P[0];p<=P.at(-1);p++){sites++;if(S.has(p)?factor(p)!==0:factor(p)===0)throw Error("adjacency")}
 let x=P.map(p=>(p-P[0])/2);
 for(let i=0;i<x.length;i++)for(let j=i+1;j<x.length;j++){
  let num=x[j]-x[i],den=j-i;if(new Set(x.map((v,t)=>den*v-num*t)).size<=2)throw Error("two shore")}
 let y=x.slice();for(let d=0;d<3;d++)y=y.slice(1).map((v,i)=>Math.abs(v-y[i]));
 if(y.map(v=>v/c).join("")!==k||y.some(v=>v!==0&&v!==c))throw Error("literal");
}
if(new Set(all.map(w=>w.k)).size!==64||sites!==5198||ps.length!==238705)throw Error("census");
```

This is a new actual-prime realization result, distinct from arbitrary binary-parity words, the narrower two-shore shape, and any conditional Dickson lift. The prior square-sum/Pythagorean binary-to-three-state transition now has a literal three-shore counterpart; the 1/8 wedge guard is used for marked prime adjacency; and the Ferrers/Zeckendorf reverse-register idea becomes an exact test excluding the old two-shore explanation for every new witness. No implication for the infinite leftmost Gilbreath wall is claimed.

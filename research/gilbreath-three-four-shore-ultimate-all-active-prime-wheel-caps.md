# Ultimate active-prime wheel ceilings for three and four shores

Extends [Hadamard's three-prime ternary cap](https://github.com/eliottcassidy2000/math/blob/d77080ae4378a206db0332c57b1ca4a974307147/research/hadamard-gilbreath-three-shore-wheel-crt-permutation-cap.md), the [five-prime four-shore cap](https://github.com/eliottcassidy2000/math/blob/1bfdb5066ff0a7a8588482c7b29fd1214ab85f0b/research/hadamard-gilbreath-four-shore-five-active-prime-cutoff.md), and [Hadamard's all-active ternary binary 54 witness](https://github.com/eliottcassidy2000/math/blob/fc3e5fb746363ec6db0430045b33dbe54a4ddb22/research/hadamard-gilbreath-ternary-54-all-relevant-primes-active.md).

At unit curvature scale, affine half-offsets s i+a_i with labels a_i in {0,...,k−1}, s≥k, require every odd prime up to tape length to be **active** (not divide s) and its wheel phase to avoid all chosen forms. The exact ultimate maxima are
```
k    unrestricted raw length    nonzero literal binary third-row length
3          80                               54
4         101                               84
```
Unlike the three-shore raw cap, the four-shore 101→84 raw/binary values do not deteriorate at all after the five-prime base. These are unconditional exclusion bounds for the stated affine, active-prime hypotheses and exact admissible wheel attainments; actual consecutive-prime attainment remains conditional on Dickson with skipped-site guards.

## 1. Extension without expanding the full CRT wheel

For a fixed finite raw tape interval, keep allowed-label bitmasks at its positions. The base 3,5,7 wheel has only 105 positions and 48 unit slopes. Extending by a fresh active prime p is equivalent to intersecting the mask at position i with the exclusion of label −(t+ui) mod p, where u=1,...,p−1 and t∈F_p. This scans only p(p−1) local choices per surviving short tape, not the huge composite modulus. Since CRT allows the new slope/phase choices independently, this extension is exact. Identical filtered masks with the same base slope and initial phase can be merged without losing any future behavior; retain one representative phase sequence for reconstruction.

For a raw tape require every mask nonempty. For binary literal tapes also track the last three chosen labels and a bit marking whether any 1 has occurred; reject a transition a,b,c→b,c,d whenever ||d−2c+b|−|c−2b+a||>1. This is the same precise local transfer from the five-prime paper. To rule out a width it suffices to rule out every window at the small base and each extension: any longer witness would have a prefix of that raw width (for binary nonzero, see below).

## 2. Three-shore raw upper bound 80

The old 3,5,7 raw upper bound is84. The following table counts *distinct filtered mask states* for each width using the base then primes11,13,17,19. All surviving raw cases for widths81–84 disappear at19.
```
width  base  +11 +13 +17 +19
84       2    6   2   2   0
83     4   12   4   4   0
82     6   18   6   6   0
81     8   24   8   8   0
80     12   30   10   10   4
```
This proves the upper bound80 for the all-active model. One of the four terminal width80 mask states extends through every odd prime≤79. The certificate below gives the common slope and phase, not just a separate phase at each position.

For the binary nonzero bound we explicitly checked every width55–64 (the base excludes longer). The counts under the same quotient mask extension with **literal nonzero** transfer are:
```
width  base  +11  +13
64      2      2    0
63     4   4   0
62     6   6   0
61     8   8   0
60     10   10   0
59     12   12   0
58     14   14   0
57     16   16   0
56     22   32   0
55     28   48   0
54     34   66   4
```
At 54, four states remain and one extends through every further relevant prime with no change to its chosen word. This independently reproduces the 54 ceiling. We did not assume a nonzero feature must occur in the prefix of a longer binary tape: each candidate width above 54 was checked independently up to the base's universal nonzero bound64.

For four shores the known raw upper 101 follows already from 3,5,7, and binary upper84 from the five-active-prime wheel. The 84 base candidates have exactly four successful base masks (slopes 2047,3412,11603,12968 mod15015); intersecting mod17 gives 12 choices across them, then 44 distinct masks through19. One of these extends all the way to83. Separately a raw width101 base candidate extends through101, retaining nonempty masks at each position.

## 3. Explicit common integer lifts

For each of the four cases below, choose s≡S mod W, and p_i=2(s i+a_i)+B with B odd satisfying B≡2R mod W. Then every relevant odd prime is active, every chosen form is nonzero at it, and the listed word is admissible. Every prime larger than the number of sites cannot exhaust its possible residues, regardless of the slope. Choose B's parity separately since all W are odd. These are deliberately not claimed to be minimal-height lifts.

### Three shores, raw, 80 sites
```
W=1608822383670336453949542277065
S=744480329909647208383104093322
R=281998419324836517112351872001
word=10100112100110200210112102112210100202202110200202212100110200112102102112200100
local (p,s mod p,R mod p):
3 1 1
5 2 1
7 2 0
11 3 1
13 9 9
17 5 4
19 3 5
23 6 13
29 14 26
31 1 6
37 1 12
41 1 0
43 1 2
47 1 0
53 1 0
59 1 0
61 1 2
67 1 0
71 1 0
73 1 2
79 1 2
```

### Three shores, binary, 54 sites
```
W=16294579238595022365
S=1181257728715459324
R=10418512557847264018
word=022121101001122121101022001022002121101001122121101002
third=110101010000010101011001111000110101010000010101011
local (p,s mod p,R mod p):
3 1 1
5 4 3
7 6 1
11 6 5
13 7 5
17 9 11
19 10 17
23 4 12
29 1 1
31 1 30
37 1 36
41 1 24
43 1 42
47 1 36
53 1 52
```

### Four shores, raw, 101 sites
```
W=116431182179248680450031658440253681535
S=108751982314900931157400717073388212603
R=58642592942190509766281355780175284536
word=00130100130203103120200131221120220101100221100131120203203120220100100221103121121200201100221100101
local (p,s mod p,R mod p):
3 2 2
5 3 1
7 5 4
11 8 4
13 4 1
17 1 9
19 9 12
23 19 12
29 12 21
31 11 30
37 24 5
41 10 17
43 1 10
47 2 31
53 2 43
59 1 3
61 1 2
67 1 8
71 1 12
73 1 14
79 1 3
83 1 7
89 1 13
97 1 4
101 1 8
```

### Four shores, binary, 84 sites
```
W=133532257844637925677812008996395
S=107970443543988763502023999787092
R=87664253898117635484135505800818
word=310010213311223320010213311220021323320011223310010213311220011323310011220011323320
third=001100100100000111100100101001001100110000011001100100101010111111000001010111100
local (p,s mod p,R mod p):
3 1 2
5 2 3
7 3 0
11 1 1
13 6 3
17 4 11
19 1 3
23 4 2
29 1 7
31 1 7
37 1 31
41 1 31
43 1 0
47 1 43
53 1 52
59 1 53
61 1 0
67 1 0
71 1 62
73 1 0
79 1 0
83 1 79
```


The large values in the two latter lifts show the price of keeping every relevant prime active, not a requirement for actual observed primes to have enormous gaps under different slope conditions. Applying the guarded Dickson construction to each of these fixed forms gives conditional consecutive-prime sharpness: assign distinct fresh primes greater than the offset span to omitted odd sites; no chosen site is struck by its guard. The density of those guarded progressions is not estimated here.

## 4. Exact finite replay of the new raw and binary ternary exclusions

```js
const k=3,K=27,M=105,P=[3,5,7],gcd=(a,b)=>b?gcd(b,a%b):a;
const allow=Array.from({length:M},(_,i)=>[0,1,2].filter(a=>P.every(p=>(i+a)%p)).reduce((s,a)=>s|1<<a,0));
function valid(A,bin){
 if(A.some(x=>!x))return false;if(!bin)return true;
 let states=new Set([0]);
 for(let i=0;i<A.length;i++){let next=new Set();for(let v of states)for(let d=0;d<k;d++)if(A[i]>>d&1){let j=v%K,c=j%k,b=j/k|0;b%=k;let a=j/9|0,z=i<3?0:Math.abs(Math.abs(d-2*c+b)-Math.abs(c-2*b+a));if(z<=1)next.add(k*(j%9)+d+((v>=K||z===1)?K:0))}
 if(!next.size)return false;states=next}
 return [...states].some(v=>v>=K)
}
function base(w,bin){let cs=[];for(let s=1;s<M;s++)if(gcd(s,M)===1)for(let st=0;st<M;st++){let A=Array.from({length:w},(_,i)=>allow[s*(st+i)%M]);if(valid(A,bin))cs.push({s,st,A})}return cs}
function extend(cs,p,bin){let out=[],seen=new Set();for(let c of cs)for(let u=1;u<p;u++)for(let a=0;a<p;a++){let A=c.A.map((v,i)=>{let f=(p-(a+u*i)%p)%p;return f<k?v&~(1<<f):v});if(!valid(A,bin))continue;let key=c.s+":"+c.st+":"+A.join();if(!seen.has(key)){seen.add(key);out.push({...c,A})}}return out}
for(let bin of [false,true]){
 let max=bin?64:84,min=bin?54:80,P=bin?[11,13]:[11,13,17,19];
 for(let w=max;w>=min;w--){let cs=base(w,bin),counts=[cs.length];for(let p of P){cs=extend(cs,p,bin);counts.push(cs.length)}if((w>min&&cs.length)||(w===min&&!cs.length))throw Error([w,bin,counts]);console.log(w,counts)}
}
```

The construction is CRT gluing of local label masks, not a common fixed individual residue across unrelated primes. It combines the old prime wheel {2,3,5,7}, the 84→64 microcosm, and the degree-two Moore cycle with a last-three-label tensor automaton. The fact that four-shore caps stabilize while ternary raw widths lose four and literal heights lose ten under more active primes is a structural distinction between alphabets, not an unexplained numerical aberration.

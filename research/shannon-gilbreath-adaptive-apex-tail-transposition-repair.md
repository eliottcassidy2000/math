# Repair the uncontracted 15-gap adaptive apex chamber by one tail swap

Continues [Cauchy's signed Pascal transfer](https://github.com/eliottcassidy2000/math/blob/1d0270ba11a748dd4e4b005ba210706d9c57300d/research/cauchy-gilbreath-adaptive-exact-apex-signed-pascal-one-lie-conditional-primes.md) and [the exponential bridge ledger](https://github.com/eliottcassidy2000/math/blob/068c0012377535c6062feb6e72160ce6fcc1980e/research/shannon-interval-adaptive-one-lie-exponential-bridge-ledger.md). Cauchy's complete 8192-sign search excluded the first-sign/all-positive-tail chamber at 15 gaps. The repair is to keep the very first later sign, not to force the entire tail positive.

**Theorem.** The missing 15-gap uncontracted certificate exists. Therefore the exact unrestricted adaptive one-lie count n−1+R (R minimal with 2^R≥n+R), even when just the exact integer apex is wanted, holds at every L=4,...,30 and also L=32,33,36. The new certificates are valid before any trusted contraction, hence also after arbitrary trusted intervals (subject to the small-quotient physical-capacity exceptions in the bridge ledger). Actual consecutive-prime necessity is still conditional on Dickson, using Cauchy's packet-wide lift. No binary-only necessity claimed.

## Recovering the actual chamber derivative

At L=15 choose the first absolute row
[
(2,1,4,8,16,32,64,128,256,512,1024,2048,4096,8192).
]
This only transposes the first two exponential positions. Every later comparison is strict. Reverse the signed difference operator along the actual absolute triangle. Its gradient at this row is
[
(1,-1,12,-72,247,-575,946,-1126,975,-607,264,-76,13,-1).
]
Choose signs on the initial gap comparisons given by mask 35 (bits 0,1,5 set denote a minus sign). The resulting derivative on the sixteen physical prefix heights is
[
(-1,3,9,-95,403,9,43,-2443,4173,-3683,2453,-1211,429,-103,15,-1).
]
All 32,767 nonempty subsets of the fifteen nonground coefficients have nonzero sum. The sum of all coefficients, and the first moment of all coefficients, are both zero, as required by the difference geometry.

To realize these signs in one common strict integral chamber, multiply the chosen row by A=q·2^(L+5), where q is the common positive residue modulus, and prescribe the signed differences of consecutive gaps using the mask. Start with G_0 sufficiently large, e.g. A·2^L. Every gap is positive; the first absolute row is exactly the prescribed scaled row. Each strict comparison in all later rows has margin at least A, since the unscaled integers differ by at least one. Every shift of the physical height vector by coordinates in {-q,0,q} changes the first absolute row by at most 4q; later differences at most double this bound at each layer. All signs therefore persist in the whole packet. The apex is affine in the packet with the computed coefficient vector c. Its grounded subset-sum separation is exactly Cauchy's sufficient certificate, so the exponential bridge lower bound transfers.

This is a concrete repair of a failed restricted chamber, not a disproof of any earlier exclusion.

## New exact certificates

A swap of -1 means no transposition; otherwise exchange row positions swap and swap+1 before computing the signed adjoint. The first-comparison sign mask is interpreted by ordinary integer binary digits.

| L | swap | sign mask |
|---|---:|---:|
| 15 | 0 | 35 |
| 29 | -1 | 62252939 |
| 30 | -1 | 16384 |
| 32 | -1 | 1018161878 |
| 33 | 0 | 231753082 |
| 36 | -1 | 131072 |

The broader mask search was heuristic discovery; each supplied certificate is exhaustively exact. No claim for 31,34,35 or any unlisted higher length.

```js
const rows=[{"L":15,"swap":0,"mask":35,"d":[1,-1,12,-72,247,-575,946,-1126,975,-607,264,-76,13,-1],"c":[-1,3,9,-95,403,9,43,-2443,4173,-3683,2453,-1211,429,-103,15,-1]},{"L":29,"swap":-1,"mask":62252939,"d":[-1,27,-351,2925,-17550,80730,-296010,888030,-2220075,4686825,-8436285,13037895,-17383860,20058300,-20058300,17383860,-13037895,8436285,-4686825,2220075,-888030,296010,-80730,17550,-2925,351,-27,1],"c":[1,-29,-296,-2250,-12051,112905,-475020,-215280,3700125,-10015005,20030010,-8521500,-35023365,27747315,42791040,-77558760,67863915,-35023365,852150,1282710,1134705,148005,1399320,-152100,-42705,-23751,3600,-296,-29,1]},{"L":30,"swap":-1,"mask":16384,"d":[1,-28,378,-3276,20475,-98280,376740,-1184040,3108105,-6906900,13123110,-21474180,30421755,-37442160,40116600,-37442160,30421755,-21474180,13123110,-6906900,3108105,-1184040,376740,-98280,20475,-3276,378,-28,1],"c":[1,-30,435,-4060,27405,-142506,593775,-2035800,5852925,-14307150,30045015,-54627300,86493225,-119759850,65189475,5348880,65189475,-119759850,86493225,-54627300,30045015,-14307150,5852925,-2035800,593775,-142506,27405,-4060,435,-30,1]},{"L":32,"swap":-1,"mask":1018161878,"d":[1,-30,435,-4060,27405,-142506,593775,-2035800,5852925,-14307150,30045015,-54627300,86493225,-119759850,145422675,-155117520,145422675,-119759850,86493225,-54627300,30045015,-14307150,5852925,-2035800,593775,-142506,27405,-4060,435,-30,1],"c":[1,28,-494,-3160,-19720,-91756,-336168,3080844,1187550,4637100,7283640,8844420,7283640,1400700,-298449150,565722720,-601080390,565722720,-471435600,347373600,-165702810,8844420,7283640,4637100,2375100,705744,851382,-83636,-35960,4960,-494,28,1]},{"L":33,"swap":0,"mask":231753082,"d":[-1,-1,31,-449,4263,-29225,154287,-652337,2268235,-6609109,16361211,-34766437,63901355,-102172109,142690551,-174532457,187253725,-176290339,145535421,-105163747,66315605,-36335099,17195421,-6973187,2397865,-689479,162657,-30655,4437,-463,31,-1],"c":[-1,3,28,388,-5130,38200,-217000,-314538,-1117848,-2724976,-5411228,-8653124,117073018,-264741256,125555022,8676536,393628088,-725330246,685369824,-572524928,289547310,-8867636,-10840828,5028930,-33539660,11079438,-1181564,-333510,-219530,21318,5394,-526,33,-1]},{"L":36,"swap":-1,"mask":131072,"d":[1,-34,561,-5984,46376,-278256,1344904,-5379616,18156204,-52451256,131128140,-286097760,548354040,-927983760,1391975640,-1855967520,2203961430,-2333606220,2203961430,-1855967520,1391975640,-927983760,548354040,-286097760,131128140,-52451256,18156204,-5379616,1344904,-278256,46376,-5984,561,-34,1],"c":[1,-36,630,-7140,58905,-376992,1947792,-8347680,30260340,-94143280,254186856,-600805296,1251677700,-2310789600,3796297200,-5567902560,7307872110,-3930284160,-259289580,-3930284160,7307872110,-5567902560,3796297200,-2310789600,1251677700,-600805296,254186856,-94143280,30260340,-8347680,1947792,-376992,58905,-7140,630,-36,1]}];
function grad(row){let signs=[],x=row.slice();while(x.length>1){let s=x.slice(1).map((v,i)=>Math.sign(v-x[i]));if(s.includes(0))throw Error("zero comparison");signs.push(s);x=s.map((v,i)=>v*(x[i+1]-x[i]))}let d=[1];for(let s of signs.reverse()){let e=Array(s.length+1).fill(0);for(let i=0;i<s.length;i++){e[i]-=d[i]*s[i];e[i+1]+=d[i]*s[i]}d=e}return d}
function coef(d,mask){let c=Array(d.length+2).fill(0);for(let i=0;i<d.length;i++){let w=d[i]*(Math.floor(mask/2**i)%2?-1:1);c[i]+=w;c[i+1]-=2*w;c[i+2]+=w}return c}
function zeroFree(c){let v=c.slice(1),h=v.length>>1,a=[0],b=[0],s=new Set;for(let i=0;i<h;i++){let x=v[i],n=a.length;for(let j=0;j<n;j++){let y=a[j]+x;if(y===0)return false;a.push(y)}}for(let i=1;i<a.length;i++)s.add(a[i]);for(let i=h;i<v.length;i++){let x=v[i],n=b.length;for(let j=0;j<n;j++){let y=b[j]+x;if(y===0||s.has(-y))return false;b.push(y)}}return true}
for(let {L,swap,mask,d:expected,c:expectedC} of rows){let row=Array.from({length:L-1},(_,i)=>2**i);if(swap>=0)[row[swap],row[swap+1]]=[row[swap+1],row[swap]];let d=grad(row),c=coef(d,mask);if(d.some((v,i)=>v!==expected[i])||c.some((v,i)=>v!==expectedC[i])||!zeroFree(c)||c.reduce((a,b)=>a+b,0)!==0||c.reduce((a,b,i)=>a+b*i,0)!==0)throw Error("certificate");console.log(L,"pass")}
```

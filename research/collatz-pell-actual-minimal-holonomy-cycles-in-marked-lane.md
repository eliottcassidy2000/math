# Actual Pell square reports with minimal bad rings of lengths 4 through 10

The [three-report example](https://github.com/eliottcassidy2000/math/blob/7cfab1b6162a730e9478d4528792a3a1444fcedc/research/collatz-pell-actual-bank-odd-holonomy-triple.md) shows pairwise compatibility is insufficient. The following examples strengthen that result: a single minimally inconsistent family exists at every size from four through ten, even after imposing the trusted lane e≡1 (mod 3). Deleting *any* one report yields exactly two exponent classes modulo the lcm of the remaining clocks and 3. In particular the ten-report example passes every nine-report consistency check.

This is a result about arbitrary supplied square reports, not a longer Collatz exclusion and not an assertion about arithmetic tapes. No all-size existence over actual Pell primes is claimed.

## Construction and proof

Let y_e be the √6 coefficient of (1+√6)(5+2√6)^e. At a prime p the square report is y_e² mod p. Each row below has a full square period D, which is odd and coprime to 3. Its reflection center c is defined by the square equality e~c−e. The two local labels e,f are both taken modulo D. The marked lane simply lifts every such label uniquely modulo 3D; it never changes compatibility on an overlap since the residue mod 3 is the same in every row.

In the cycle order, consecutive clocks share a factor q and their centers agree mod q. Nonconsecutive clocks are coprime. The incoming and outgoing overlap factors for a row are coprime; pick e at center/2+1 on both, except at the final outgoing overlap use center/2−1. Set f=c−e. The residues of e and f differ by 2 on each odd shared factor, so an edge forces equal choices except the last edge, which forces opposite choices. There is no globally consistent orientation. Removing any row gives a path, whose two consistent orientations each glue by generalized CRT into one class, now also with the marked ternary residue.

To find long examples I searched odd square clocks up to characteristic 150,000. A fast preliminary filter computes the order of V=(5+2√6)^2 by dividing the norm-one group bound and obtains c by a discrete logarithm of (73−28√6)/25 to base V. The witnesses do not rely on trusting that search: the replay below finds all labels by traversing each full clock and checks all one-row deletions directly.

## Tables and replay

Entries are cyclically ordered. Each row is [p, D, c, incoming overlap, outgoing overlap, e, f, report].

```js
const examples = [
  [4, [
    [1847,923,607,13,71,766,764,1827],
    [709,355,39,71,5,198,196,689],
    [349,175,69,5,7,18,51,66],
    [6733,3367,503,7,13,88,415,878]
  ]],
  [5, [
    [1847,923,607,13,71,766,764,1827],
    [709,355,39,71,5,198,196,689],
    [349,175,69,5,7,18,51,66],
    [20173,10087,10009,7,11,39,9970,11433],
    [27743,13871,6808,11,13,127,6681,19236]
  ]],
  [6, [
    [98773,49387,7421,29,13,130,7291,13941],
    [135277,67639,45251,13,11,104,45147,129821],
    [101749,50875,47550,11,5,16,47534,18147],
    [22189,11095,7680,5,7,26,7654,18255],
    [22079,11039,2878,7,19,110,2768,17866],
    [1103,551,142,19,29,186,507,566]
  ]],
  [7, [
    [53591,26795,8998,5,23,15,8983,16340],
    [97381,48691,34436,23,73,429,34007,77349],
    [106727,53363,18449,73,17,1159,17290,62777],
    [72047,36023,20625,17,13,37,20588,39825],
    [30133,15067,6884,13,19,232,6652,27702],
    [2927,1463,918,19,7,61,857,471],
    [123551,61775,37353,7,5,33,37320,46881]
  ]],
  [8, [
    [25189,12595,38,11,5,20,18,25169],
    [142391,71195,59343,5,29,20,59323,11235],
    [112403,9367,5577,29,17,78,5499,103419],
    [1597,799,596,17,47,299,297,287],
    [50101,25051,24378,47,13,581,23797,34568],
    [2417,403,81,13,31,243,241,2035],
    [55117,27559,17720,31,7,181,17539,12769],
    [95327,47663,7738,7,11,62,7676,17574]
  ]],
  [9, [
    [81839,40919,17962,17,29,108,17854,3482],
    [38917,19459,17585,29,11,21,17564,38127],
    [1607,803,359,11,73,582,580,1587],
    [129209,21535,12769,73,5,363,12406,110094],
    [119831,59915,53644,5,23,28,53616,72462],
    [2437,1219,721,23,53,971,969,427],
    [108863,54431,25790,53,13,494,25296,22085],
    [97007,48503,19732,13,7,39,19693,33981],
    [23087,11543,7167,7,17,4,7163,21948]
  ]],
  [10, [
    [56951,28475,16260,5,17,56,16204,52128],
    [57901,28951,21224,17,13,5,21219,1969],
    [68927,34463,8575,13,11,70,8505,42611],
    [46573,23287,14207,11,29,246,13961,36000],
    [81373,40687,461,29,23,565,40583,72278],
    [149087,74543,58375,23,7,128,58247,23528],
    [148861,74431,50010,7,31,51,49959,117668],
    [83639,41819,34510,31,19,175,34335,75823],
    [135623,67811,6105,19,43,194,5911,20986],
    [52889,8815,945,43,5,194,751,23360]
  ]]
];
const gcd=(a,b)=>b?gcd(b,a%b):a;
for (const [n,rows] of examples) {
  for (const [p,D,c,q,r,e,f,w] of rows) {
    for(let d=2;d*d<=p;d++) if(p%d===0) throw Error("nonprime");
    if(gcd(D,6)!==1 || (e+f-c)%D) throw Error("invalid clock");
    let x=1,y=1,j=0,out=[];
    do {
      if(y*y%p===w) out.push(j);
      const a=(5*x+12*y)%p; y=(2*x+5*y)%p; x=a; j++;
    } while(!((x===1&&y===1)||(x===p-1&&y===p-1)));
    if(j!==D || String(out)!==String([e,f].sort((a,b)=>a-b))) throw Error("wrong labels");
  }
  for(let omit=-1;omit<n;omit++){
    let count=0;
    for(let s=0;s<1<<n;s++){
      if(omit>=0&&((s>>omit)&1))continue;
      const es=rows.map((r,i)=>r[5+((s>>i)&1)]);
      if(es.every((x,i)=>i===omit||es.every((y,j)=>j===omit||
        (x-y)%gcd(rows[i][1],rows[j][1])===0))) count++;
    }
    if(count!==(omit<0?0:2)) throw Error([n,omit,count]);
  }
}
```

The geometric distinction is between local tests and a loop of compatible transports. The ternary lane is a genuine extra mark but is orthogonal to these loops: every overlap uses a prime other than 3. This translates the marked pentagon lesson into physical Pell reads: a fixed cap on tested subfamilies needs a separate structural theorem, not just pairwise or ternary-mark agreement.

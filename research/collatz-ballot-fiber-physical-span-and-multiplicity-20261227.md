# Ballot exit multiplicity has a physical residue-span obstruction

Use the positive shortcut T and a ballot word of length k with a odds, i.e. 3^{A_t}>=2^t for every prefix. Its carry C=sum_{j=1}^a 3^(a-j)2^i_j. The [first five genuine exit collisions](https://github.com/eliottcassidy2000/math/commit/80e791b631f7de2ade6bd8dee34d37a9e5a03654) show that C mod 3^a is not an injective marked read. The [renewable gap-four code](https://github.com/eliottcassidy2000/math/commit/a4ba91ca2c603515e3414d9221d54463429c6c53) makes this question composable. The following uniform bound is independent of any particular gate dictionary.

## 1. Universal physical span lemma

The exact extremes over all a-odd ballot marked lists are

    C_min=3^a−2^a,
    C_max=sum_(j=1)^a 3^(a−j) 2^floor(log_2(3^(j−1))),
    W_a=(C_max−C_min)/3^a.

Any arbitrary such list can be extended by terminal zeros to the common k=floor(log_2 3^a): its last odd is no later than floor(log_2 3^(a−1)), and the terminal ballot condition holds by definition of k. Thus an equal residue modulo 3^a gives a literal common-horizon exit y after choosing the compatible y residue, and all its preimages lie in an interval of length W_a by the exact identity x=(2^k y−C)/3^a. The same bound holds for any fixed admissible shorter horizon. Positivity of all starts can be forced by translating y by a large multiple of 3^a, shifting all starts by the same multiple of 2^k.

More generally all ballot preimages with a common k,a and exits within an interval of length D have initial span <=W_a+2^k D/3^a<=W_a+D. Distinct words/pointed exits yield distinct initial integers. This is physical integer geometry, not a projected collision count.

For every ballot prefix of length 5 the source mod 32 is exactly one of

    7, 15, 27, 31.

Check the 32 residues, or observe that the first two flags must be odd, leaving eight residues, of which four pass the next three constraints. In particular **no three consecutive gap-four starts x,x+4,x+8 can all be ballot for five steps**, and the smallest span of any three ballot starts is 12, achieved by 27,31,39 modulo the period. Any two distinct ballot starts are congruent mod4.

Consequently if W_a<12, all marked carry fibers contain at most two words. Since W_a<8 implies W_a+4<12, two literal adjacent exits y,y+4 cannot have three or more distinct preimages under a first stage of equal k,a in that range, even if the two exits are joined by a later 34-step gate. This forbids a common class of compounded reverse histories regardless of the gate dictionary. It does not forbid different first-stage horizons or odd counts, or non-ballot paths.

## 2. Exact finite prefix packing bounds

The 13-step ballot bank has exactly 367 residues modulo 8192. For j distinct ballot starts let d_j be their minimum possible span, allowing wrap across a residue period. The exact span from that bank, and hence a lower bound at every longer horizon, is:

| j | min span d_j | first a with W_a>=d_j | fiber upper bound through a |
|---:|---:|---:|---:|
|2|4|21|1 through 20 (exact carry search extends to 21)|
|3|12|54|2 through 53|
|4|24|104|3 through 103|
|5|44|186|4 through 185|
|6|56|237|5 through 236|
|7|76|320|6 through 319|
|8|84|354|7 through 353|

The table does not claim existence of higher-multiplicity fibers at these thresholds. The first gap-four collisions are at a=22 by the earlier exact certificate. The no-three-adjacent-exit preimages criterion applies through a=36, since W_a<8 in that range. In particular a=22..28, where an explicit high-lift search found 5,20,267,2523,6623,36260,79799 double pairs respectively at maximal common horizon, requires no enumeration to exclude a third history in the adjacent-exit composition. The table's larger a exclusion uses only the 13-bit prefix bank, not an extrapolated collision census.

For leading behavior,

    W_a ~ a/(6 ln 2).

Each normalized upper term equals (1/3)2^(-{(j−1)log_2 3}); the irrational rotation is uniformly distributed, so its mean is (1/3)integral_0^1 2^(-t)dt=1/(6 ln 2). The normalized lower sum is bounded and tends to 1. Monotonicity of W_a is exact: W_a is a sum of nonnegative termwise differences.

## 3. All-order sublinear multiplicity bound

Let H=h_2(log_3 2)=0.949955527188... and let B(h) denote the number of length-h ballot words. The [two-ended exact 3/2 ballot bound](https://github.com/eliottcassidy2000/math/commit/1fdfc0fb70466ed3105d238e414af7d1c3c9a91c), with zero wall, gives

    B(h)=O(2^(H h)/(h+1)^(3/2)).

For clarity under a Bernoulli tilt with alpha=log_3 2, the nonnegative centered walk with endpoint in [j,j+1) has probability <=C(j+2) h^(-3/2): the first third and reversed last third have survival costs O(h^(-1/2)) and O((j+2)h^(-1/2)), and the middle has maximum atom O(h^(-1/2)). The inverse path probability is constant times 2^(Hh) w^(-j), w=alpha/(1−alpha)>1. Sum over j>=0. This is a word-count theorem; it does not randomize any fixed physical orbit.

For any common carry residue of a odd positions lift to the maximal common horizon as in section 1. Choose h=ceil(log_2(a+1)), so h<=k (for a>=2) and 2^h>a>=W_a. The entire input interval of length W_a fits inside one period of the first h parity residues, or across its seam without any repeated residue. Every allowed point corresponds to a distinct ballot word of length h. Therefore

    max over carry residues #{marked lists} =
        O(a^H/(log(a+2))^(3/2)).

This is sublinear, compared to the elementary width bound O(a). It also applies to an exit interval of diameter D with first-stage common horizon k, by choosing h=ceil(log_2(a+D+1)) when h<=k. If h>k, the obvious number-of-cylinders bound can be used instead (an interval longer than a period may contain multiple actual positive starts, so one must not claim a bound independent of D for literal points).

The same method with a fixed finite-state controller gives the smaller controller entropy H_controller, as long as its tilted walk meets the hypotheses of the cited controller theorem. This bound cannot by itself improve the entropy exponent of the total ballot-address count; it is a worst-fiber bound and not a lower count of actual prime or Collatz histories.

## 4. Reproducible integer thresholds and modular bank

```js
function pow3(a){return 3n**BigInt(a)}
function ballot(x,k){
 let y=BigInt(x),a=0;
 for(let j=1;j<=k;j++){let e=Number(y%2n);a+=e;
  if(pow3(a)<(1n<<BigInt(j)))return false;
  y=e?(3n*y+1n)/2n:y/2n}
 return true;
}
let bank=Array.from({length:8192},(_,i)=>i).filter(x=>ballot(x,13));
if(bank.length!==367)throw Error("bank");
let d=[];
for(let m=2;m<=8;m++){let q=Infinity;
 for(let i=0;i<bank.length;i++){let j=i+m-1;
  q=Math.min(q,bank[j%bank.length]+8192*Math.floor(j/bank.length)-bank[i])}
 d.push(q);
}
if(String(d)!=="4,12,24,44,56,76,84")throw Error("span");
let P=1n,hi=0n,two=1n,z=1n,ans=new Map();
for(let a=1;a<=354;a++){while(2n*z<=P)z*=2n;
 hi=3n*hi+z;P*=3n;two*=2n;let W=hi-(P-two);
 for(let t of [4,8,...d.slice(1)])if(W>=BigInt(t)*P&&!ans.has(t))ans.set(t,a);
}
if(String([...ans.values()])!=="21,37,54,104,186,237,320,354")throw Error("thresholds");
console.log(d,[...ans]);
```

Archive links: the named dyadic residues in the [first collision certificate](https://github.com/eliottcassidy2000/math/commit/80e791b631f7de2ade6bd8dee34d37a9e5a03654) turn modular equivalence into actual input distances; the [symmetric finite-history bound](https://github.com/eliottcassidy2000/math/commit/1fdfc0fb70466ed3105d238e414af7d1c3c9a91c) supplies the prefix entropy bound without discarding it as a mere probability; the [midpoint Hall rectangle argument](https://github.com/eliottcassidy2000/math/commit/4be534787bcd4d087bb5ab85747dd404084cac28) parallels the difference between a projection and named points in its fiber. The smaller [gate dictionary](https://github.com/eliottcassidy2000/each-problem/commit/b134a338b0d711470a83e9332a39dc46253caab7) has an all-length special decoder; the present theorem applies instead to all ballot words of equal odd count and common horizon, independent of dictionary. No infinite positive path or Collatz proof follows.

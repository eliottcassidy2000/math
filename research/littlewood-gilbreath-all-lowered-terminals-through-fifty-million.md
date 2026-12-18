# Every lowered odd terminal through fifty million has apex one

This extends [the exact interval scan through ten million](https://github.com/eliottcassidy2000/math/blob/1f1f7fc3d9f74363ec2d12400ebe5fd2a727972b/research/gilbreath-lower-odd-terminals-ten-million-unbounded-depth.md). Among consecutive odd-prime pairs q<p≤50,000,000, freeze the genuine prefix through q and replace p by **any odd integer** x with q<x≤p. All **21,998,862 strict replacements** and **3,001,132 genuine endpoints** have leading apex 1. The last prime checked is 49,999,991. This statement is about changing the last label only, with all earlier labels fixed.

The exact folded half-gap interval is permanently contained in [0,1] from depth **165** on throughout the scan (before the final mixed comparison). The latest threshold is attained at p=20,831,717, preceded by 20,831,711: its gap is only 6. The separate maximum for the first width-one interval is depth **161** at p=20,831,533, preceded by 20,831,323. These are different tests. Likewise the [mod-3 coalescence scan](https://github.com/eliottcassidy2000/math/blob/26e377aea35481d2de3387dca5599a83c7a56a78/research/littlewood-gilbreath-mod3-terminal-coalescence-through-fifty-million.md) also reaches a maximum of 165 through the same prime bound, but at different endpoints and for a different replacement class. That scan verifies only invariance with respect to the true apex; this scan independently certifies that the true apex equals 1.

## Induction beyond the stored rows

Use the unchanged scan in the linked ten-million proof and retain K=384 rows. The initial allowed first half-gap is [1,(p−q)/2]. Before the last comparison, the maps z↦|z−a| send integer intervals to integer intervals exactly, so two bounds describe all allowed odd x simultaneously. For a long prefix, if the new interval at depth K is inside [0,1], all untracked half-drivers in the preceding genuine prefix are in [0,1] by induction. The remaining folds preserve [0,1], and the preceding apex 1 gives the last result |2z−1|=1. Short prefixes are checked to the last even cell. The base (2,3) has apex 1. This justifies the finite scan without assuming the conjecture. The recorded maximum last nonbinary row permits the sharper reported bound 165 over the tested range.

## Exact replay

Use the scan function in the linked source with the following invocation (instead of its original ten-million assertions):

```js
const v=scan(50000000,384);
if(v.checked!==3001132||v.alternatives!==21998862||v.lastPrime!==49999991||
 String(v.late)!=="165,20831711,20831717"||
 String(v.width)!=="161,20831323,20831533,0,1"||
 String(v.nonbinaryDriver)!=="161,17051981,17051989")
 throw Error("census");
console.log(v);
```

The strict-replacement count independently telescopes to (49,999,991−3)/2−3,001,132=21,998,862. The source's CRT-cluster obstruction still prevents extrapolating a fixed depth to all primes.

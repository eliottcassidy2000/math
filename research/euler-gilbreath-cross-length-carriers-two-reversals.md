# The two cross-length wheel carriers exchange rank twice

Follow the same eight minimum physical supports in the [cross-length closure doublet](https://github.com/eliottcassidy2000/math/blob/419f128a0baa363ea74db75acb0f02d8ab2edd52/research/gilbreath-cap-nine-cross-depth-closure-doublet.md), now through **every run length from 24 down to 1**. Count all marked masks contained in each support, without changing supporting sites between levels.

The 32-site carrier starts ahead at length 24, falls behind at 23–21, ties at 20 and 19, and takes the lead again permanently from 18 through 1. At length 2 it also reveals a hidden split: two 32-site supports carry 50 words and the other two carry 51. No other tested length separates those four; the four 30-site supports have identical counts at all 24 lengths.

```
length    30-site carrier    32-site carrier
  24              4                  5
  23              8                  7
  22             11                 10
  21             13                 12
  20             15                 15
  19             16                 16
  18             16                 18
  17             16                 19
  16             17                 20
  15             18                 21
  14             19                 22
  13             20                 23
  12             21                 24
  11             22                 27
  10             23                 29
   9             24                 30
   8             25                 32
   7             26                 36
   6             27                 38
   5             28                 41
   4             29                 42
   3             31                 44
   2             33                 50 or 51
   1             37                 55
```

These rows can be read as *joint exact survival signatures* to leading order. In each support, requiring all of its sites and excluding extra masks of all 24 lengths costs only a relative O(1/log Y): the catalog union is finite, and each extra word requires a strictly larger support. Also, any phase with one of these complete signatures already has the corresponding counts at 24, 23 and 22. The three-length minimum theorem therefore still certifies the minimum support for the extended signatures. For the two versions with 50 or 51, each pair supplies its own positive leading coefficient. The difference in the carrier size continues to set the two-log frequency advantage, regardless of their rank in word counts at the newly read length.

## Replay

After running the linked exact closure replay (with b its length-23 closure object), append:

```js
const want=[[4,5],[8,7],[11,10],[13,12],[15,15],[16,16],
 [16,18],[16,19],[17,20],[18,21],[19,22],[20,23],[21,24],
 [22,27],[23,29],[24,30],[25,32],[26,36],[27,38],[28,41],
 [29,42],[31,44],[33,50,51],[37,55]];
for(let L=24;L>=1;L--){
 const masks=make(L).map(([w,s])=>{
   let N=2*s%1155;if(!(N%2))N+=1155;
   let O=[N];for(const d of w)O.push(O.at(-1)+2*Number(d));return O;
 });
 const raw=[8,7].map(j=>b.lead[j][3].map(U=>
   masks.filter(A=>A.every(x=>U.includes(x))).length));
 const got=raw.flatMap(q=>[...new Set(q)].sort((a,b)=>a-b));
 if(got.join()!==want[24-L].join())throw Error("cross-length profile");
 if(L===2&&raw[1].filter(v=>v===50).length!==2)throw Error("50/51 split");
}
```

This retains actual supports instead of fitting an interpolation between the first three counts. It is a wheel phase theorem, not simultaneous prime attainment.

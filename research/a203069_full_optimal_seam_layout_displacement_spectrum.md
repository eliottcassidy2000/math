# Exact displacement spectra of all 1,395 optimal block layouts

The [64-row equality classification](additive_seam_exact_64_optimal_mask_rigidity.md) makes a width-seven layout equivalent to putting each coset of one three-space in a consecutive block of eight. The earlier [A203069 layout calculation](https://github.com/eliottcassidy2000/translations/blob/16937f10c68e78cfa83d2e77f48de8ba7331cd8b/additive-seam/a203069-bandwidth-barrier.md) gives least displacement six. Here is the full distribution under the actual order and the 3,5,7 surrogate; both orders first take the values 1 through 64 in occurrence order, then subtract one.

## Only the endpoints of a coset matter

Let p_0<…<p_7 be the current positions of a coset. Uncrossing on a line shows its best placement into slot j matches p_i to 8j+i. The sequence p_i−i is nondecreasing, so its maximum displacement comes from i=0 or i=7. At displacement threshold d, the permitted integer slots for the coset therefore form exactly the interval
```
ceil((p_7−7−d)/8) ≤ j ≤ floor((p_0+d)/8),
```
intersected with 0,…,7. A perfect assignment of these eight intervals to slots is found by processing them in increasing right endpoint, using the earliest still available slot in each interval. To prove this greedy rule, in a feasible completion swap the chosen earliest feasible slot with the one that completion assigns to the current interval. The other interval had room for the earlier slot and has no smaller right endpoint than the current interval, so it can use the displaced slot instead. This is the finite interval form of Hall's condition; it removes all inner permutations and all block-order search. Binary search gives the exact displacement for each mask.

## Exact finite census

Rows below give displacement and the numbers of masks in the actual and wheel orders respectively. Distinct spectra begin only at 21, well above their common minimum of six and with the same unique minimizing kernel.
```
 d       actual  wheel
 6          1      1
 7          1      1
 8          6      6
 9          7      7
16          3      3
17          6      6
18          3      3
19         16     16
20         16     16
21         72     80
22         24     16
30          4      4
31          8      8
32         19     19
33          6      6
34         13     13
35         18     18
36         24     24
37        132    136
38         56     52
43         56     56
44          8      8
45        120    120
46          8      8
47        504    504
48        136    136
49        128    128
```
No other displacement occurs. This differs from the earlier bandwidth spectrum, which asks for the current width rather than the minimum displacement to a width-seven repair.

## Exact replay (JavaScript)

```js
function order(wheel) {
  let seen=new Set([1]),P=[0],x=1;
  function good(s){
    if(!(s&1))return false;
    if(wheel)return [3,5,7].some(p=>s>p&&s%p===0);
    for(let p=3;p*p<=s;p+=2)if(s%p===0)return true;
    return false;
  }
  while(P.length<64){
    let y=1; while(seen.has(y)||!good(x+y))y++;
    seen.add(y); if(y<=64)P.push(y-1); x=y;
  }
  return P;
}
let kernels=new Map();
for(let i=1;i<64;i++) for(let j=i+1;j<64;j++) for(let k=j+1;k<64;k++){
  let a=[0,i,j,k,i^j,i^k,j^k,i^j^k].sort((x,y)=>x-y);
  if(a[1])kernels.set(a.join(),a);
}
if(kernels.size!==1395)throw Error("kernel census");
function profile(P) {
  let pos=Array.from({length:64},(_,i)=>P.indexOf(i)),hist={};
  for(let K of kernels.values()){
    let used=new Set(),E=[];
    for(let i=0;i<64;i++)if(!used.has(i)){
      let S=K.map(x=>x^i); S.forEach(x=>used.add(x));
      let r=S.map(x=>pos[x]); E.push([Math.min(...r),Math.max(...r)]);
    }
    function ok(d){
      let J=E.map(([a,b])=>[Math.max(0,Math.ceil((b-7-d)/8)),
                             Math.min(7,Math.floor((a+d)/8))])
             .sort((a,b)=>a[1]-b[1]);
      let mask=0;
      for(let [l,h] of J){
        let j=l; while(j<8 && (mask>>j&1))j++;
        if(j>h)return false;
        mask|=1<<j;
      }
      return true;
    }
    let a=0,b=64;
    while(a<b){let d=(a+b)>>1;if(ok(d))b=d;else a=d+1;}
    hist[a]=(hist[a]||0)+1;
  }
  return hist;
}
console.log(profile(order(false)),profile(order(true)));
```

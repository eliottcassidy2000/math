# Four even padding sites reduce the Gilbreath flag cost to linear

In a reverse absolute-difference row, forbid descending comparisons with odd difference before the final flagged row. Start at the exact terminal row (0,0,1,0,0), taking the [right parity lineage](https://github.com/eliottcassidy2000/abstract-structures/blob/921987409f6517cff17350ca64dcbee64da341ea/abstract-concepts/gilbreath-centered-unit-flag-parity-run-obstruction.md): at depth d its first d+2 entries are even and its final three entries have the forced four-period parity suffix. Exact zero padding gives [triangular height](https://github.com/eliottcassidy2000/math/blob/af695f42e4dd7ff9411514151f6f2fcdfd73c95f/research/weil-gilbreath-zero-padded-flag-forced-triangular-growth.md). Allowing arbitrary even padding still gives a [linear lower bound](https://github.com/eliottcassidy2000/math/blob/0269853646932690d25562dc16dafffcac74a0b6/research/heraclitus_gilbreath_right_flag_unbounded_even_padding_20261216.md). **Four nonzero even sites per row suffice for an explicit infinite reverse history of height at most 2d+3.** This matches the order of growth of that lower bound, with only four active padding entries.

## The construction

Use depth-one row (0,0,0,1,1,1). For d≥2 put
```
padding = [2 floor(d/2), 2d−2, 2, 0 repeated (d−2) times, 2]
suffix  = [2d−1, (1 if d odd else 2d), c_d]
```
where the eight cases of c_d in residue order d=0,1,…,7 mod 8 are
```
0, 1, 2d+1, 2d, 2, 3, 2d+3, 2d+2.
```

At depth two the row is (2,2,2,2,3,4,5), whose differences give depth one. From d+1 back to d the first two padding differences are 2 floor(d/2) and 2d−2, by subtraction of the displayed linear values; the next difference and the last padding difference are both 2 and the intervening entries are zero. The first suffix comparison is an increase from 2 to 2(d+1)−1. At the second suffix comparison the output is 2d on even d, obtained by going down from 2d+1 to 1, which is legal because 2d is even; on odd d the output is 1, obtained by going up. For the third, the table gives |c_(d+1)−b_(d+1)|=c_d where b is the second suffix entry. The differences descend only for d≡3,7 mod 8, when c_d is even. Every odd comparison before the terminal flag is therefore upward. The ever-widening zero strip lies strictly between three left padding entries and one right padding entry, not inside the final three-cell suffix.

## Finite sparse-pad exactness and a reduction

If at most two padding entries may be positive per row, they stay zero forever: at the first nonzero reverse padding, every entry of that padding must equal the same positive value, because all its differences are zero. Its length is at least three. Thus for such a cap the exact minimum remains triangular at every depth.

With **three** positives, a finite exact check finds the same triangular minimum through depth 20. In particular depth 20 needs height 210 with three allowed padding positives, but the four-site construction reaches it at height 40. The check does not rule out a three-site improvement beyond that depth.

The finite certificate compresses the growing zero strip exactly. If at most K padding sites are positive, padding length K(K+1) contains a consecutive run of K zeros by pigeonhole. In each predecessor these zeros come from K+1 equal padding entries, necessarily zero since otherwise there would be too many positives. The run therefore grows one site per step and can be represented by its first K zeros with the excess removed after every reverse step. Keep its start address when enumerating states; the zero run then splits the two unchanged boundary strips. For a fixed height and support cap this is a finite directed reachability problem, with a cycle exactly when an indefinite continuation exists. The upper-bound construction does not require finite-state search.

This concerns only a synthetic crop and its named right lineage. Its boundary profile is two integer integrations in the zero-pad case, versus coupled boundary growth and a periodic sign reset in the four-site case. It does not establish the reflected case, the unrestricted isolated-flag problem, or the prime-2 wall.

## Replay

```js
function row(d){
 if(d===0)return [0,0,1,0,0];
 if(d===1)return [0,0,0,1,1,1];
 const z=[0,1,2*d+1,2*d,2,3,2*d+3,2*d+2][d%8];
 return [2*Math.floor(d/2),2*d-2,2,...Array(d-2).fill(0),2,2*d-1,d%2?1:2*d,z];
}
for(let d=1;d<=1000;d++){const a=row(d),b=row(d-1);if(a.slice(1).some((x,i)=>Math.abs(x-a[i])!==b[i]||(b[i]%2&&x<a[i])))throw Error("bad reverse step");}

function next(a,B,K,gap=-1){
 const out=[];const z=[];const pad=a.length-2;
 function push(j,k){if(j===a.length){const r=z.slice();if(gap>=0)r.splice(gap,1);out.push(r);return;}
   const x=z[j],v=a[j];
   for(const b of (v===0||v%2?[x+v]:[x+v,x-v]))
     if(b>=0&&b<=B&& (j+1>=pad||(b%2===0&&k+ +(b>0)<=K))){
       z[j+1]=b;push(j+1,k+(j+1<pad?+(b>0):0));
     }
 }
 for(let x=0;x<=B;x+=2){z[0]=x;push(0,+(x>0));}
 return out;
}
function capacity(B,K){
 const depth=K*(K+1)-2;
 let bank=[[0,0,1,0,0]];
 for(let d=1;d<=depth;d++){
  bank=[...new Map(bank.flatMap(x=>next(x,B,K)).map(x=>[x.join(),x])).values()];
  if(!bank.length)return {B,K,max:d-1};
 }
 const cached=new Map();let max=0;
 for(const row of bank){
   const L=row.length-3;
   let gap=0;while(gap+K<=L && !row.slice(gap,gap+K).every(x=>!x))gap++;
   if(gap+K>L)throw Error("no gap");
   const f=(x)=>{
    const key=gap+":"+x.join();
    if(cached.has(key))return cached.get(key);
    cached.set(key,Infinity);
    let h=0;
    for(const y of next(x,B,K,gap))h=Math.max(h,1+f(y));
    cached.set(key,h);return h;
   };
   max=Math.max(max,f(row));
 }
 return {B,K,max:depth+max,states:cached.size};
}
for(let d=1;d<20;d++){
 const B=(d+1)*(d+2)/2-1;
 if(capacity(B,3).max!==d)throw Error("unexpected triangular threshold");
}
```

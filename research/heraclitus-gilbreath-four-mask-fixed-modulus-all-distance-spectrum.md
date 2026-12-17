# Four-mask fixed-read spectrum through modulus 17

After the [exact modulus-five all-fault law](https://github.com/eliottcassidy2000/math/blob/7ed41df3e99c9b083d877fa4a59a2520ce39ae23/research/heraclitus-gilbreath-mod-five-four-mask-all-fault-budgets.md) and the [one-error modulus thresholds](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md), here is the full fixed-bank rate across these moduli. Address and guard choices are the same, repeat reads are allowed, zeros are allowed, and the distance requirement is D=2t+e+1.

| Fixed modulus | Exact fractional reads per unit distance | Exact integer reads for every D |
|---|---:|---|
| 2 | 4 | 4D |
| 3, 6 | 7/2 | ceil(7D/2) |
| 4, 9 | 7/4 | ceil(7D/4) for 9 only |
| 5, 10 | 5/3 | ceil(5D/3) |
| 7, 8, 12, 14 | 3/2 | ceil(3D/2) for 7, 8, 14 only |
| 11, 13, 15 | 4/3 | ceil(4D/3) |
| 16 | 9/7 | ceil(9D/7) |
| 17 | 1 | D |

For 4 and 12 the fraction is sharp as an asymptotic rate; the general integer residue cases are not asserted here. As immediate strict examples, modulus 4 fails at distance 1 with two reads, and modulus 12 fails at distance 2 with three. Notice the reversal from modulus 8 to 9 and again from 11 to 12. Modulus 16 and 11 tie at D=3 and D=5, but at D=7 their minimum lengths are 9 and 10 respectively. These are fixed banks, so the [feedback-only holes](https://github.com/eliottcassidy2000/math/blob/c63044eeab485024f7e3fafd4d722407e0dd613c/research/gilbreath-four-mask-feedback-only-moduli.md) do not contradict the integer column.

## Exact replay, without a floating-point optimizer

Enumerate each allowed row as an address s and one of 16 guard masks. For modulus m and denominator k, the certificate D is a list of mask pairs and integer weights such that each allowed row separates witness weight at most k. Therefore n rows with minimum distance δ have kn≥δ times the sum of the witness weights. P is a multiset of rows (encoded by address, residual factors, and multiplicity) attaining distance at least k at exactly the sum of the witness weights. This proves the fractional lower bound, the sharp rate, and an exact integer bank at multiples of k. For the claimed exact integer all-distance cases, the remainder-bank lists give one matching upper bound at every residue, including the whole repeatable block. Concatenation finishes the proof at arbitrary distance. No assumption on actual prime masks is used.

```js
const cert=[
{"m":2,"k":1,"D":[[0,1,1],[1,3,1],[3,7,1],[7,15,1]],"P":[[1,[0,1,1,1],1],[5,[1,0,1,1],1],[9,[1,1,0,1],1],[13,[1,1,1,0],1]]},
{"m":3,"k":2,"D":[[2,6,2],[4,12,1],[4,5,1],[9,11,2],[5,12,1]],"P":[[1,[2,1,1,1],1],[5,[1,2,1,1],2],[10,[2,1,0,1],2],[13,[2,1,1,2],1],[14,[1,2,1,0],1]]},
{"m":4,"k":48,"D":[[2,4,1],[1,2,10],[1,4,1],[5,7,4],[2,8,1],[6,7,4],[3,7,7],[5,8,4],[3,11,9],[1,8,1],[6,8,4],[4,8,10],[3,8,7],[3,12,12],[3,4,9]],"P":[[1,[2,1,1,1],2],[5,[1,2,1,1],2],[5,[2,2,1,1],8],[9,[1,1,2,1],2],[9,[2,1,2,1],8],[9,[1,2,2,1],8],[10,[3,3,3,1],6],[13,[1,1,1,2],2],[13,[2,1,1,2],8],[13,[1,2,1,2],8],[13,[1,1,2,2],8],[14,[3,3,1,3],6],[14,[3,1,3,3],6],[14,[1,3,3,3],6],[14,[3,3,3,3],4]]},
{"m":5,"k":3,"D":[[0,2,1],[0,4,1],[3,11,1],[1,6,1],[4,5,1]],"P":[[11,[2,1,4,1],1],[11,[2,3,4,1],1],[13,[4,1,1,2],1],[15,[1,2,1,4],1],[15,[1,2,3,4],1]]},
{"m":6,"k":2,"D":[[6,14,1],[3,7,2],[6,7,1],[7,14,1],[13,15,2]],"P":[[1,[2,1,1,1],1],[9,[1,0,2,1],2],[13,[1,1,1,2],1],[13,[2,1,1,2],1],[13,[1,1,0,2],2]]},
{"m":7,"k":2,"D":[[0,1,1],[0,9,1],[1,9,1]],"P":[[12,[6,2,5,1],1],[13,[1,1,6,2],1],[15,[2,5,1,4],1]]},
{"m":8,"k":2,"D":[[0,1,1],[1,4,1],[0,4,1]],"P":[[5,[6,2,1,1],1],[13,[1,1,6,2],1],[14,[7,3,7,3],1]]},
{"m":9,"k":4,"D":[[13,15,1],[2,11,1],[2,10,1],[4,6,1],[2,3,1],[9,13,2]],"P":[[5,[6,2,1,1],1],[9,[1,6,2,1],1],[10,[2,1,3,1],1],[13,[5,1,6,2],2],[14,[1,2,1,3],2]]},
{"m":10,"k":3,"D":[[8,9,1],[10,14,1],[3,11,1],[4,6,1],[9,14,1]],"P":[[11,[2,1,4,1],1],[11,[2,8,4,1],1],[13,[4,1,1,2],1],[15,[6,2,1,4],1],[15,[1,2,8,4],1]]},
{"m":11,"k":3,"D":[[0,2,1],[2,6,1],[0,8,1],[0,12,1]],"P":[[9,[10,6,2,1],1],[13,[3,10,1,2],1],[13,[3,10,6,2],1],[14,[4,1,7,3],1]]},
{"m":12,"k":72,"D":[[0,1,36],[1,8,36],[0,8,36]],"P":[[9,[10,1,2,1],4],[10,[11,7,3,1],20],[13,[1,10,1,2],18],[13,[2,10,1,2],10],[13,[1,1,6,2],6],[14,[3,11,7,1],12],[14,[3,11,1,3],8],[14,[3,1,7,3],16],[14,[1,11,7,3],12],[14,[3,11,7,3],2]]},
{"m":13,"k":3,"D":[[0,1,1],[0,2,1],[0,8,1],[0,11,1]],"P":[[9,[10,6,2,1],1],[13,[1,10,6,2],1],[14,[2,11,1,3],1],[14,[2,1,7,3],1]]},
{"m":14,"k":4,"D":[[0,1,1],[1,3,1],[9,13,1],[2,11,1],[5,10,1],[4,12,1]],"P":[[9,[10,1,2,1],2],[13,[1,10,6,2],2],[15,[2,12,1,4],2]]},
{"m":15,"k":3,"D":[[0,1,1],[0,8,1],[1,3,1],[2,11,1]],"P":[[11,[12,8,4,1],1],[13,[14,10,1,2],1],[13,[14,1,6,2],1],[15,[1,12,8,4],1]]},
{"m":16,"k":7,"D":[[0,1,1],[0,2,2],[0,4,1],[0,8,2],[0,10,1],[3,12,1],[7,13,1]],"P":[[10,[11,7,3,1],1],[13,[1,10,1,2],1],[13,[1,10,6,2],1],[13,[14,10,6,2],1],[14,[15,11,7,1],1],[14,[15,11,1,3],1],[14,[15,1,7,3],2],[14,[15,11,7,3],1]]},
{"m":17,"k":1,"D":[[0,1,1]],"P":[[15,[16,12,8,4],1]]}
];
const banks={
  2: [[[1,[0,1,1,1]],[5,[1,0,1,1]],[9,[1,1,0,1]],[13,[1,1,1,0]]]],
  3: [[[1,[2,1,1,1]],[5,[1,2,1,1]],[9,[1,1,2,1]],[13,[1,1,1,2]]],[[1,[2,1,1,1]],[5,[1,2,1,1]],[5,[1,2,1,1]],[9,[1,1,2,1]],[9,[1,1,2,1]],[13,[1,1,1,2]],[13,[2,1,1,2]]]],
  5: [[[7,[3,4,1,1]],[15,[1,1,3,4]]],[[1,[2,1,1,1]],[6,[2,3,1,1]],[15,[1,1,3,4]],[15,[1,2,3,4]]],[[7,[3,4,1,1]],[11,[2,3,4,1]],[13,[4,1,1,2]],[15,[1,1,3,4]],[15,[1,2,3,4]]]],
  6: [[[1,[2,1,1,1]],[5,[1,2,1,1]],[9,[1,1,2,1]],[13,[1,1,1,2]]],[[1,[2,1,1,1]],[5,[1,2,1,1]],[5,[1,2,1,1]],[9,[1,1,2,1]],[9,[1,1,2,1]],[13,[1,1,1,2]],[13,[2,1,1,2]]]],
  7: [[[5,[6,2,1,1]],[13,[1,1,6,2]]],[[9,[3,1,2,1]],[13,[1,3,6,2]],[15,[2,5,1,4]]]],
  8: [[[5,[6,2,1,1]],[13,[1,1,6,2]]],[[5,[6,2,1,1]],[13,[1,1,6,2]],[14,[7,3,7,3]]]],
  9: [[[5,[6,2,1,1]],[13,[1,1,6,2]]],[[1,[2,1,1,1]],[9,[1,6,2,1]],[13,[5,1,6,2]],[14,[1,2,1,3]]],[[1,[2,1,1,1]],[5,[6,2,1,1]],[9,[1,6,2,1]],[13,[1,1,6,2]],[13,[5,1,6,2]],[14,[1,2,1,3]]],[[5,[6,2,1,1]],[5,[6,2,1,1]],[9,[1,6,2,1]],[13,[1,1,6,2]],[13,[5,1,6,2]],[13,[5,1,6,2]],[14,[1,2,1,3]]]],
  10: [[[7,[8,4,1,1]],[15,[1,1,8,4]]],[[1,[2,1,1,1]],[6,[7,3,1,1]],[15,[1,1,8,4]],[15,[1,2,8,4]]],[[7,[8,4,1,1]],[11,[2,8,4,1]],[13,[4,1,1,2]],[15,[1,1,8,4]],[15,[1,2,8,4]]]],
  11: [[[5,[1,2,1,1]],[15,[5,1,8,4]]],[[9,[1,1,2,1]],[13,[3,10,1,2]],[13,[3,10,6,2]]],[[9,[1,6,2,1]],[13,[3,10,1,2]],[13,[3,10,6,2]],[15,[5,1,8,4]]]],
  13: [[[1,[2,1,1,1]],[13,[1,10,6,2]]],[[1,[2,1,1,1]],[13,[1,10,6,2]],[15,[3,12,8,4]]],[[5,[6,2,1,1]],[13,[1,10,6,2]],[14,[2,1,7,3]],[15,[3,12,8,4]]]],
  14: [[[5,[6,2,1,1]],[13,[1,1,6,2]]],[[9,[10,1,2,1]],[13,[1,10,6,2]],[15,[2,12,1,4]]]],
  15: [[[1,[2,1,1,1]],[15,[1,12,8,4]]],[[5,[6,2,1,1]],[13,[14,1,6,2]],[15,[1,12,8,4]]],[[11,[12,8,4,1]],[13,[14,10,1,2]],[13,[14,1,6,2]],[15,[1,12,8,4]]]],
  16: [[[5,[1,2,1,1]],[14,[15,1,7,3]]],[[5,[1,2,1,1]],[14,[15,1,7,3]],[14,[15,11,7,3]]],[[5,[6,2,1,1]],[13,[14,1,6,2]],[13,[1,10,6,2]],[14,[15,11,7,3]]],[[1,[2,1,1,1]],[9,[1,6,2,1]],[13,[1,10,1,2]],[13,[14,10,6,2]],[14,[15,1,7,3]],[14,[15,11,7,3]]],[[5,[1,2,1,1]],[5,[6,2,1,1]],[13,[14,1,6,2]],[13,[1,10,6,2]],[14,[15,1,7,3]],[14,[15,11,7,3]],[14,[15,11,7,3]]],[[5,[1,2,1,1]],[9,[10,6,2,1]],[13,[14,10,1,2]],[13,[1,10,6,2]],[14,[15,1,7,3]],[14,[15,1,7,3]],[14,[15,11,7,3]],[14,[15,11,7,3]]],[[9,[10,6,2,1]],[10,[11,7,3,1]],[13,[1,10,1,2]],[13,[14,10,1,2]],[13,[1,10,6,2]],[14,[15,1,7,3]],[14,[15,1,7,3]],[14,[15,11,7,3]],[14,[15,11,7,3]]]],
  17: [[[15,[16,12,8,4]]]]
};
function replay(){
 const f=(m,s,j)=>Math.max(1,s+1-4*j)%m;
 const report=(m,row,x)=>row.reduce((z,a,j)=>z*((x>>j&1)?a:1)%m,1);
 const sep=(m,row,x,y)=>+(report(m,row,x)!==report(m,row,y));
 function bankcheck(m, rows, want) {
   for(const [s,row] of rows)
     if(s<0||s>15||row.length!==4||row.some((a,j)=>a!==1&&a!==f(m,s,j)))
       throw Error("illegal row: "+m);
   for(let x=0;x<16;x++)for(let y=x+1;y<16;y++)
     if(rows.reduce((n,[s,row,w])=>n+w*sep(m,row,x,y),0)<want)
       throw Error("short distance: "+[m,x,y,want]);
 }
 for(const {m,k,D,P} of cert){
   const a=D.reduce((n,[x,y,w])=>n+w,0);
   if(P.reduce((n,[s,row,w])=>n+w,0)!==a)throw Error("unequal optima: "+m);
   for(let s=0;s<16;s++)for(let g=0;g<16;g++){
     const row=Array.from({length:4},(_,j)=>(g>>j&1)?f(m,s,j):1);
     if(D.reduce((n,[x,y,w])=>n+w*sep(m,row,x,y),0)>k)
       throw Error("overweight row: "+m);
   }
   bankcheck(m,P,k);
   const list=banks[m];
   if(list) for(let j=0;j<list.length;j++){
     const d=j+1;
     if(list[j].length!==Math.ceil(a*d/k))throw Error("remainder length: "+m);
     bankcheck(m,list[j].map(([s,row])=>[s,row,1]),d);
   }
   if(list && a*list.length%k)throw Error("full block must be exact: "+m);
 }
}
replay();
```

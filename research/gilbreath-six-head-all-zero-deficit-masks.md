# All modular zero masks in the six-head fringe

This completes the [one-zero-per-field tables](https://github.com/eliottcassidy2000/math/blob/4a385dcf08445ddb5b97146a6c750240223604b9/research/weil-gilbreath-six-head-fringe-one-zero-named-slot.md) for arbitrary named zero masks. Keep the six-entry head model with a forced odd primorial P. Each fringe prime is >100 and its position is d=L−p∈{0,…,5}, leaving missing tail labels d,…,5. The normalized head deficits at a prime are arbitrary residues (the actual positive, strictly decreasing deficits can be obtained by CRT). An individual head index belongs to a named zero mask Z iff its deficit vanishes mod that prime.

- The field **forces** p|k for a passing multiplier k exactly when Z contains every missing tail label. Otherwise the unit veto set has size at most 5−|Z|: choose one unfilled label r; each nonzero head index other than r can veto at most one multiplier by hitting that label.
- If both primes are forced the exact first multiplier is pq. With just p forced, replace k by p times a trial multiplier and rescale the other field by p; its exact single-field table applies unchanged. A lone forced prime needs exactly itself.
- If neither field is forced, the sharp worst multiplier over every zero-mask profile and allowed pair of fringe positions is **10**, higher than both the nonzero and symmetric one-zero worst cases. The maximizing regime has d=3 with one zero, and e=5 with none. A zero at index 3 can raise the worst multiplier instead of lowering it, because it permanently fills that named hole.

## A sharp example

For p=103 at d=3 and q=101 at e=5 (L=106), prescribe normalized deficits
```
mod 103: -20, -12, -6, 0, -5, 2
mod 101: -5, -24, -21, -16, -9, 100
```
The p chart vetoes 2,3,4,5, and q vetoes 1,6,7,8,9. Neither vetoes 10. Their CRT lifts can be taken positive and strictly decreasing by adding sufficiently large decreasing multiples of pq, then scaling by P. Taking the plateau at least the largest actual deficit produces a nonnegative strictly increasing head and keeps the small-prime head residues equal to the plateau. This is a different head, not a counterexample to the factor-two law for the original Gilbreath data.

## Exact unforced tables

In each row of the single table d is fixed and columns count zeros z=0,…,5, excluding masks that force the field. The six two-field matrices have rows counting zeros in the first field and columns counting zeros in the second. Entries are the maximum possible smallest passing multiplier, not the size of a veto set.

```
single
0: 2 2 2 2 2 1
1: 3 3 3 3 2 1
2: 3 3 4 3 2 1
3: 4 5 4 3 2 1
4: 6 5 4 3 2 1
5: 6 5 4 3 2 1

0,2
4 4 5 4 3 2
4 4 5 4 3 2
4 4 5 4 3 2
4 4 5 4 3 2
4 4 5 4 3 2
3 3 4 3 2 1

0,4
7 6 5 4 3 2
7 6 5 4 3 2
7 6 5 4 3 2
7 6 5 4 3 2
7 6 5 4 3 2
6 5 4 3 2 1

1,3
6 6 6 5 4 3
6 6 6 5 4 3
6 6 6 5 4 3
6 6 6 5 4 3
5 6 5 4 3 2
4 5 4 3 2 1

2,4
7 8 7 5 4 3
7 8 7 5 4 3
8 8 7 6 5 4
8 7 6 5 4 3
7 6 5 4 3 2
6 5 4 3 2 1

3,5
9 8 7 6 5 4
10 9 8 7 6 5
9 8 7 6 5 4
8 7 6 5 4 3
7 6 5 4 3 2
6 5 4 3 2 1

1,5
8 7 6 5 4 3
8 7 6 5 4 3
8 7 6 5 4 3
8 7 6 5 4 3
7 6 5 4 3 2
6 5 4 3 2 1
```

The search below assigns at most one normalized deficit per named slot. A trial multiplier k hits a missing label r at slot i iff the deficit equals k(i−r); a zero at label r resolves r on all unit trials. For two fields, partition the proposed rejected prefix into sets that each field can veto. Exhaustive search of that partition is exact since CRT decouples the two fields slot by slot. A branch covers the scarcest unmet (k,r) first; only the deficit choices that cover some requirement need to be explored. Unused coordinates may be filled nonzero later without undoing any veto. No modular aliases arise: for the upper test k≤10, two candidate integer products differ by at most 100. The elementary cardinality bound gives a priori first passing ≤11; if a row ever reaches 11 the bound itself proves no higher result, so the replay never needs k=11 products.

Archive links: [single-hole programmability](https://github.com/eliottcassidy2000/math/blob/179aff7602d7e320f5ad1de0765eb520ae17a6e5/research/gilbreath-constant-tail-arbitrary-fringe-multiplier-programmability.md), [rational-head order constraints](https://github.com/eliottcassidy2000/math/blob/9085b17661b80df114f00cfe039a63c37562ae63/research/gilbreath-two-hole-separated-rational-head-threshold.md), and [named Witt coordinates across a comparison](https://github.com/eliottcassidy2000/math/commit/569ae775eb6df8e46761d7396395b2817dcfc7e8) distinguish a named slot from a freely replaceable numerical aggregate. All results are local residue tests, not consecutive-prime constructions.

```js
function table(){
const pop=x=>x.toString(2).replaceAll('0','').length, forced=(d,Z)=>((63^((1<<d)-1))&~Z)===0;
const memo=new Map();
function can(d,Z,K){
 if(!K||forced(d,Z))return true;
 if(pop(K)>5-pop(Z))return false;
 let key=d+','+Z+','+K;if(memo.has(key))return memo.get(key);
 const holes=Array.from({length:6-d},(_,i)=>d+i).filter(i=>!(Z>>i&1));
 const available=[],opts=Array.from({length:6},()=>new Map());let n=0;
 for(let b=K;b;b&=b-1){const k=32-Math.clz32(b&-b);for(const h of holes){
  for(let i=0;i<6;i++)if(!(Z>>i&1)&&i!==h){const q=k*(i-h),M=opts[i];M.set(q,(M.get(q)??0)|(1<<n));}n++;
 }}
 for(let j=0;j<n;j++)available.push(opts.flatMap((M,i)=>[...M.values()].filter(m=>m>>j&1).map(m=>[i,m])));
 const U=(1<<n)-1;function f(S,T){
  if(S===U)return true; let A=null;
  for(let j=0;j<n;j++)if(!(S>>j&1)){const b=available[j].filter(([i])=>!(T>>i&1));if(!b.length)return false;if(!A||b.length<A.length)A=b;}
  return A.some(([i,m])=>f(m|S,T|(1<<i)));
 }
 const yes=f(0,Z);memo.set(key,yes);return yes;
}
let single=Array.from({length:6},()=>Array(7).fill(null)),rows=[];
for(let d=0;d<6;d++)for(let Z=0;Z<64;Z++)if(!forced(d,Z)){let n=1;while(can(d,Z,(1<<n)-1))n++;const j=pop(Z);single[d][j]=Math.max(single[d][j]??0,n);rows.push([d,Z,n]);}
const pair={};
for(const [d,e] of [[0,2],[0,4],[1,3],[2,4],[3,5],[1,5]]){
 const out=Array.from({length:6},()=>Array(6).fill(null));
 for(let A=0;A<64;A++)if(!forced(d,A))for(let B=0;B<64;B++)if(!forced(e,B)){
  const i=pop(A),j=pop(B);let k=out[i][j]??1;
  for(;k<=10&&k<=10-i-j;k++){const F=(1<<k)-1;let valid=false;
   for(let S=F;;S=(S-1)&F){
    if(can(d,A,S)&&can(e,B,F^S)){valid=true;break;}
    if(!S)break;
   }
   if(!valid)break;
  }
  out[i][j]=k;
 }pair[d+','+e]=out;
}
return {single,pair,memo:memo.size};

}
const Z=table();
if(Z.pair["3,5"][1][0]!==10||Math.max(...Object.values(Z.pair).flat(2))!==10)throw Error("table");
const p=[-20,-12,-6,0,-5,2],q=[-5,-24,-21,-16,-9,100];
const hit=(A,d,P,k)=>Array.from({length:6-d},(_,j)=>d+j)
 .every(r=>A.some((v,i)=>(v-k*(i-r))%P===0));
for(let k=1;k<=10;k++)if((hit(p,3,103,k)||hit(q,5,101,k))!==(k<10))throw Error("witness "+k);
```

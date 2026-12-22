# Exact fixed interval budgets on two-, three-, and four-gap prime windows

This extends [Fermat's five-through-eleven classification](https://github.com/eliottcassidy2000/math/blob/19ca2ef8946f2751912c5067fdec432aec9f4b00/research/fermat-gilbreath-all-fixed-fault-frontiers-five-through-eleven-gaps.md) to the three smaller nontrivial sizes. Ordered prime residues modulo 12 are trusted, and we ask for the interior half-gap apex. The required fixed report distance is d=2t+e+1 (t lies, e erasures); below we take d>=2. Paid intervals are distinct. The pair in parentheses is (minimum paid reads, simultaneously minimum maximum physical interval length).

| Gaps | d | Without authenticated span | With authenticated span |
|---:|---:|---:|---:|
| 2 | 2 | (3,2) | (2,1) |
| 3 | 2 | (4,2) | (3,1) |
| 3 | 3 | (6,3) | (5,2) |
| 4 | 2 | (5,2) | (4,1) |
| 4 | 3 | (8,3) | (6,2) |
| 4 | 4 | (10,4) | (9,3) |

Larger d is impossible: a named interior singleton has only L incident pairs. Each vertex in the free-span graph (including the fused endpoint) has a pair of actual consecutive-prime witnesses differing in apex and only across its cut. The same holds for the separate endpoints without span. Thus minimum degree d is necessary; it forces ceil(nd/2) for n vertices. At d=L with known span, every interior vertex needs all its incident physical pairs, so all pairs except the free span are compulsory. The width lower bound is degree at endpoint 0 without span, and at interior vertex 1 with span: a width w<=L−1 leaves at most w+1 incident pairs at vertex 1. The banks below attain the minima by their all-cut distance. Recover prefix heights by unique decoding differences, after subtracting the trusted span on edges incident to the fused copy.

The exact replay verifies every position in every prime interval, equal ordered residues, the singleton (or fused endpoint) cut, and every cut of each attaining bank. For four gaps, one lie costs six reads of width two with span, versus eight of width three without span. No assertion about leading Gilbreath or all longer prime windows.

```js
const W=[[2,[[[5,6,1],[113,18,5]],[[317,20,4],[521,20,8]],[[13,6,1],[109,18,5]]],[[[317,20,4],[521,20,8]],[[317,20,4],[521,20,8]]]],[3,[[[17,12,0],[113,24,4]],[[947,24,1],[1259,24,7]],[[521,26,2],[1061,26,4]],[[11,8,0],[107,20,4]]],[[[317,30,2],[2549,30,6]],[[947,24,1],[1259,24,7]],[[521,26,2],[1061,26,4]]]],[4,[[[17,14,1],[113,26,3]],[[947,30,3],[1259,30,7]],[[311,26,3],[2111,26,5]],[[881,30,7],[2237,30,1]],[[7,12,0],[103,24,4]]],[[[877,30,7],[2221,30,5]],[[947,30,3],[1259,30,7]],[[311,26,3],[2111,26,5]],[[881,30,7],[2237,30,1]]]]],B=[[2,false,2,[3,2,[[0,1],[0,2],[1,2]]]],[2,true,2,[2,1,[[0,1],[1,2]]]],[3,false,2,[4,2,[[0,1],[0,2],[1,3],[2,3]]]],[3,false,3,[6,3,[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]]],[3,true,2,[3,1,[[0,1],[1,2],[2,3]]]],[3,true,3,[5,2,[[0,1],[0,2],[1,2],[1,3],[2,3]]]],[4,false,2,[5,2,[[0,1],[0,2],[1,3],[2,4],[3,4]]]],[4,false,3,[8,3,[[0,1],[0,2],[0,3],[1,2],[1,3],[1,4],[2,4],[3,4]]]],[4,false,4,[10,4,[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[2,3],[2,4],[3,4]]]],[4,true,2,[4,1,[[0,1],[1,2],[2,3],[3,4]]]],[4,true,3,[6,2,[[0,1],[0,2],[1,2],[1,3],[2,3],[3,4]]]],[4,true,4,[9,3,[[0,1],[0,2],[0,3],[1,2],[1,3],[1,4],[2,3],[2,4],[3,4]]]]];
function prime(n){if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;}
function check([start,span,w],L){const t=[];for(let x=start;x<=start+span;x++)if(prime(x))t.push(x);
if(t.length!==L+1||t[0]!==start||t.at(-1)!==start+span)throw Error("prime window");
let a=t.slice(1).map((x,i)=>(x-t[i])/2);
while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
if(a[0]!==w)throw Error("apex");return t;}
for(const [L,U,F] of W)for(const [type,R] of [U,F].entries())for(const [j,z] of R.entries()){
const [a,b]=z.map(c=>check(c,L)),d=a.map((x,i)=>x-b[i]);
const side=i=>type&&j===0?(i!==0&&i!==L):i===j;
if(z[0][2]===z[1][2]||d.some(x=>x%12))throw Error("same data");
for(let i=0;i<=L;i++)for(let k=i+1;k<=L;k++)if((d[i]!==d[k])!==(side(i)!==side(k)))throw Error("cut");
}
for(const [L,f,d,[size,width,E]] of B){
if(E.length!==size||Math.max(...E.map(([u,v])=>v-u))!==width)throw Error("size");
for(let b=1;b<1<<(L-Number(f));b++){
 const c=i=>i===0||f&&i===L?0:(b>>(i-1))&1;
 if(E.filter(([u,v])=>c(u)!==c(v)).length<d)throw Error("distance");
}}
```

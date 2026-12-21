# The shortest phase-271 additive theta spans 37,038

The [mixed-phase minimum](https://github.com/eliottcassidy2000/math/blob/d98edfdb5bcb2715601478a5c7852f4bdc98e53b/research/erdos-gilbreath-theta-minimum-admissible-integer-span.md) is 9,738. Requiring every root of the same [verified six-tape theta](https://github.com/eliottcassidy2000/math/blob/df6b810fe25c3642d68269f9b759fc454676f8c5/research/cauchy-gilbreath-actual-fixed-phase-theta-three-torsion.md) to lie in the original phase 271 mod 2310 raises the exact minimum admissible total span to **37,038**. There is exactly one normalized placement at that span.

In units of 2310, place the bottom row (prefix 5423) at 0,8,13 and the top row (prefix 3263) at 3,11,16. The suffix order is 453436, 615436, 435436. The maximum root shift is 36,960; appending the final 78 gives the span. All roots are distinct, so none of the six prime intervals overlap.

## Exhaustive certificate and lift

Translate the lowest root to zero. In units of 2310, the shifts are necessarily 0,b,c,a,a+b,a+c, where a≥1 and 0<b<c; the lower-in-height row can be either named row and there are six column orders. Distinctness is equivalent to a not equal to any of b,c,c−b. The root variables fix all primes dividing 2310 automatically (origin 271), and only primes 13 through 61 can saturate all 66 retained forms. At spans up to the winner, there are 5,100 candidate normalized labeled placements. Successively testing 13,17,19,23,29 leaves 178,7,3,1,1; the last candidate passes every remaining prime. The counts and uniqueness include both named row orders.

For the winner, here are the admissible origin counts and a representative residue at each small prime:
     
    prime  count  example
    13      1      7
    17      1      3
    19      1      13
    23      1      20
    29      2      18
    31      1      28
    37      4      7
    41      8      2
    43      7      2
    47      12      2
    53      11      15
    59      18      2
    61      17      8

At each chosen prime fix the displayed safe residue; use origin 271 mod 2310. For every unwanted even site in the six disjoint intervals, choose its own fresh prime greater than 37,038 and force that site divisible. This never kills a retained form, since all the offsets are distinct integers of diameter at most 37,038. At unchosen primes above 61, no 66 forms can saturate all the classes. Thus this supplies an admissible guarded family of 66 affine forms. Dickson would make the retained forms simultaneously prime. This is a minimum for admissible integer-additive layouts, not a claim of a realized prime layout.

```js
const A=[{"g":"3263453436","S":[0,6,10,22,28,36,46,52,60,66,78]},{"g":"3263615436","S":[0,6,10,22,28,40,42,52,60,66,78]},{"g":"3263435436","S":[0,6,10,22,28,36,42,52,60,66,78]},{"g":"5423453436","S":[0,10,18,22,28,36,46,52,60,66,78]},{"g":"5423615436","S":[0,10,18,22,28,40,42,52,60,66,78]},{"g":"5423435436","S":[0,10,18,22,28,36,42,52,60,66,78]}];
const solve=(A,limit)=>{
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],P=[13,17,19,23,29,31,37,41,43,47,53,59,61],M=2310;
const F=P.slice(0,6).map(p=>Array.from({length:p},(_,r)=>A.map(q=>{let m=(1<<p)-1;for(const s of q.S)m&=~(1<<((p-(M*r+s)%p)%p));return m})));
const stats=Array(P.length+1).fill(0);
for(let N=5;N<=limit;N++){let hit=[];for(let a=1;a+2<=N;a++){const c=N-a;for(let b=1;b<c;b++){if(a===b||a===c||a===c-b)continue;const X=[0,b,c,a,a+b,N];for(const perm of perms)for(let swap=0;swap<=1;swap++){const rows=Array.from({length:6},(_,i)=>3*(swap^+(i>=3))+perm[i%3]);stats[0]++;let j=0;for(;j<F.length;j++){const p=P[j],f=F[j];let m=f[X[0]%p][rows[0]];for(let i=1;i<6;i++)m&=f[X[i]%p][rows[i]];if(!m)break;stats[j+1]++;}if(j<F.length)continue;
const S=X.flatMap((v,i)=>A[rows[i]].S.map(s=>s+M*v));for(;j<P.length;j++){const p=P[j];if(new Set(S.map(s=>s%p)).size===p)break;stats[j+1]++;}if(j===P.length)hit.push({X,rows,per:perm,swap});}}}if(hit.length)return {N,span:M*N+78,hit,stats};}
return {limit,stats};
};
const out=solve(A,16);
if(JSON.stringify(out)!=="{\"N\":16,\"span\":37038,\"hit\":[{\"X\":[0,8,13,3,11,16],\"rows\":[3,4,5,0,1,2],\"per\":[0,1,2],\"swap\":1}],\"stats\":[5100,178,7,3,1,1,1,1,1,1,1,1,1,1]}")throw Error("layout census");
```

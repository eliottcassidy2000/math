# Changed pairs and static pairs together force 77 changed Moore grid lines

Continue the [full four-sector static-pair conservation](https://github.com/eliottcassidy2000/math/blob/352df7e59ddc672a4a0d3bd66347b1368bb010b3/research/moore57-trades-seventy-six-lines-four-sector-static-pairs.md) and [static-witness degree feedback](https://github.com/eliottcassidy2000/abstract-structures/blob/0edd1dd33cfaf4c167954df1213a006d4290d4a5/abstract-concepts/moore57-static-witness-feedback.md). Two distinct valid completions on identical marked axes must change **at least 77 lines in total**. No assumption that a first completion exists or that the trade bounds are attained is made.

The new budget counts pairs of **changed** cells, not just pairs of static cells. A changed pair cannot be charged to both a gained length-two path and a common neighbor on any static line. Direct gained edges take a pair too. The same number of cross contacts then has to pass the earlier budget in the opposite direction.

## Two pair budgets with one shared contact count

Let r,c be the affected line counts, u=56−r, v=56−c, T=u+v and S=uv. Let n be the number of changed cells, q their minimum gain degree, and d the total number of their neighbors in the static rectangle. An affected cell has one neighbor on each of the u static rows and each of the v static columns, with the common rectangle counted twice. Thus the three unchanged sectors of sizes S,uc,rv have respectively d,nu−d,nv−d incidences from changed cells.

Use F(a,b) for the minimum sum of k(k−1) of b nonnegative integer entries with sum a (make them differ by at most one). The gained graph on changed cells uses at least nq² ordered pairs for direct and length-two routes. Counting additional length-two routes through the three unchanged sectors uses at least F(d,S)+F(nu−d,uc)+F(nv−d,rv) pairs. All these routes are disjoint by girth five in the same completion; no loops or same-line endpoint pairs are allowed. The number of available pairs is at most n(n−1)−F(n,r)−F(n,c) by balancing changed-cell populations on both axes. Thus
```
nq² + F(d,S)+F(nu−d,uc)+F(nv−d,rv)
    ≤ n(n−1)−F(n,r)−F(n,c).
```
By the [minimum-gain reciprocity argument](https://github.com/eliottcassidy2000/math/blob/e6d12e2f2343e38c7002c0c5064ce362df6ef0de/research/gauss-moore57-trade-73-lines-minimum-gain-reciprocity.md), every changed cell has at least l=max(0,T+q−55) static-rectangle neighbors and each of the q gained neighbors of one minimum-gain cell has at least L=max(l,T+2−q). Hence d≥nl+q(L−l).

In the earlier static-pair budget let h be twice the number of edges in the static rectangle and w=S(57−T)+h the total static contacts to the affected r×c rectangle. Split its center sector into n changed and rc−n unchanged sites. Its pair cost is at least
```
F(w−d,rc−n) +
   [ F(d,n)                    if d≥nL;
     F(qL,q)+F(d−qL,n−q)        otherwise ].
```
The latter formula balances entries with a floor on the q designated ones. Add the other three unchanged-sector charges and h as in the source, and compare with S(u−1)(v−1).

## Exact joint replay

The source excludes fewer than 76 lines and restricts the profiles at 76. The replay loops over those and all allowed profiles at 77; the shared d interval surviving the first inequality and fixed h window is found by integer convex minimization. For each (r,c,q), the surviving extrema of n are:

| r,c | q | n range still passing |
|---|---:|---:|
| 36,41 | 26 | 1464–1474 |
| 37,40 | 26 | 1456–1480 |
| 38,39 | 25 | 1321–1482 |
| 38,39 | 26 | 1452–1482 |

These are extrema of a relaxation, not claimed realized trades. In particular at (36,41) no more than 12 of the 1476 affected-rectangle sites can remain unchanged. The initial (35,42) arithmetic singleton disappears: it would require all 1470 sites changed with exactly six static neighbors on average, but a minimum site's 26 gained neighbors need at least eleven each.

```js
const F=(a,b)=>a<0||(!b&&a)?Infinity:!b?0:(b*Math.floor(a/b)*(Math.floor(a/b)-1)+2*Math.floor(a/b)*(a%b));
function argmin(f,x,y){while(x<y){const k=(x+y)>>1;if(f(k)<=f(k+1))y=k;else x=k+1;}return x;}
const out=[];
for(let r=30;r<=38;r++)for(let c=r;c<=77-r;c++){
 if(r+c<76)continue;
 const u=56-r,v=56-c,S=u*v,T=u+v,A=r*c,S1=u*c,S2=r*v,budget=S*(u-1)*(v-1);
 for(let q=58-r;q<r;q++){
  const l=Math.max(0,T+q-55),L=Math.max(l,T+2-q);
  if(q*L+l>S)continue;
  let mn=Infinity,mx=0;
  for(let n=q*q+1;n<=A;n++){
   const cap=n*(n-1)-F(n,r)-F(n,c)-n*q*q;
   const d0=n*l+q*(L-l),d1=n*v;if(d0>d1)continue;
   const f=d=>F(d,S)+F(n*u-d,S1)+F(n*v-d,S2);
   const dm=argmin(f,d0,d1);if(f(dm)>cap)continue;
   let x=d0,y=dm;while(x<y){let k=(x+y)>>1;if(f(k)<=cap)y=k;else x=k+1;}const dl=x;
   x=dm;y=d1;while(x<y){let k=Math.ceil((x+y)/2);if(f(k)<=cap)x=k;else y=k-1;}const dh=x;
   for(let h=0;h<=S*(v-1);h+=2){
    const w=S*(57-T)+h,b=F(h,S)+F(S*(u-1)-h,S1)+F(S*(v-1)-h,S2)+h;
    if(b>budget)continue;
    const a=Math.max(dl,w-(A-n)*v), z=Math.min(dh,w,n*v);
    if(a>z)continue;
    const g=d=>F(w-d,A-n)+(d>=n*L?F(d,n):F(q*L,q)+F(d-q*L,n-q));
    if(b+g(argmin(g,a,z))<=budget){mn=Math.min(mn,n);mx=Math.max(mx,n);break;}
   }
  }
  if(mx)out.push([r,c,q,mn,mx]);
 }
}
if(JSON.stringify(out)!=="[[36,41,26,1464,1474],[37,40,26,1456,1480],[38,39,25,1321,1482],[38,39,26,1452,1482]]")throw Error(JSON.stringify(out));
```

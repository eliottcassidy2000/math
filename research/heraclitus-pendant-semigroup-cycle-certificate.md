# Every short pendant reset is decided by a directed cycle

This extends [Abel's short-correction semigroup test](https://github.com/eliottcassidy2000/math/blob/fb716dd6e1c29984817edeb27e5583d8fc1ea42d/research/phase-reset-pendant-short-corrections-semigroup-distance.md) and the [two-offset rotation](https://github.com/eliottcassidy2000/math/blob/f02c07c3fbe4d43f61291d15658bf7d51ae44e7e/research/heraclitus-asymmetric-pendant-reset-rotation.md). It shows why keeping only the nearest two offsets can lose the optimum.

Let G be a connected bicyclic core of minimum degree two, with pairwise coprime vertex labels. Attach a pendant R–p–q with fresh coprime labels p,q>1, let L=pq, and take the edge products as moduli. Write S for the additive semigroup of core labels, Q for the core root polynomial, and P=Q[p]_(z^R)[q]_(z^p) for the root polynomial with the pendant. Let m be the least core label. For any nonnegative integer w with

    w+2p−1 < min(m,L),

a nonzero coefficientwise nonnegative reset P H with deg H≤p−1+w exists **if and only if** the digraph on 0,…,w with edge j→k when L+j−k belongs to S contains a directed cycle, allowing a loop.

## Forward direction

Put C=[p]_(z^R) Q/(1−z). By the product formula C has formal support in S, constant term 1 and no other terms below m. Then P=C(1−z^L)/[p]. Below min(m,L) the coefficients of P H are those of H/[p]. After degree deg H its coefficients repeat with period p and sum zero per period, by writing H/[p]=(1−z)H/(1−z^p). A complete period fits in this initial window and must be nonnegative, so it vanishes. Thus H=[p]A for a nonnegative polynomial A of degree at most w.

For j in its support, nonnegativity of [z^(L+j)] P H reads

    sum_k C_(L+j−k) A_k ≥ A_j > 0.

The right side is exactly A_j because j≤w<m. Some k in the support must contribute positively, so in particular L+j−k lies in S. Every occupied vertex has an outgoing edge within the support; a finite walk then yields a directed cycle. This direction does not assume the nonzero coefficients of C are positive.

## Reverse direction

For a simple directed cycle with support J, set A=sum_(j in J) z^j. Write f(j) for the next vertex. Intervals with starts j and ends j+L (exclusive) have the same coverage as intervals with starts f(j) and ends j+L. The latter have positive lengths L+j−f(j) in S. By [the bicyclic smoothing theorem](https://github.com/eliottcassidy2000/math/blob/6826d1f829b572e09da3a9993e477fd221f794ff/research/gauss-bicyclic-reset-smoothing-exact-semigroup.md), multiplying any one of these boxes by Q preserves nonnegativity. Their sum is A[L]. Thus P[p]A=[p]_(z^R)Q[L]A is nonnegative.

This is a finite monotone test in the indicated window: a bounded semigroup table and cycle detection recover a witness, without optimizing over real polynomial coefficients. The criterion decides existence; it does not classify all optimal multipliers or claim anything about group automorphism loops.

## A mixed cycle strictly beats every two-offset repair

Use K4 minus one edge with labels 43,41 at its degree-two vertices, 53,55 elsewhere, and attach 53–2–23. All labels are pairwise coprime. Here L=46 and the only offset moves of absolute value at most nine are +3,+5,−7,−9. The best opposite-sign pair alone has width nine by the rotation law. In the full bank, width eight works via

    0 → 3 → 8 → 1 → 4 → 7 → 0.

At width seven the only negative move is 7→0, and there is no path from zero to seven by positive steps of sizes three or five. So the minimum width is exactly eight and the overhead is nine: one from [2] and eight from the mixed cycle. The best orientation overhead is forty. The replay checks the graph bound and the full output polynomial.

```js
const p=2,q=23,R=53,L=p*q;
const v=[43,41,R,55], edges=[[0,2],[0,3],[1,2],[1,3],[2,3]];
const cycle=[0,3,8,1,4,7], inS=Array(L+9).fill(false);inS[0]=true;
for(let i=1;i<inS.length;i++)inS[i]=v.some(a=>i>=a && inS[i-a]);
if(cycle.some((j,i)=>!inS[L+j-cycle[(i+1)%cycle.length]]))throw Error("cycle");
const st=Array(8).fill(0);
const visit=(j)=>{if(st[j]===1)throw Error("short cycle");if(st[j])return;st[j]=1;
  for(let k=0;k<=7;k++)if(inS[L+j-k])visit(k);
  st[j]=2;};
for(let j=0;j<=7;j++)visit(j);
const deg=v.map((_,i)=>edges.filter(e=>e.includes(i)).length);
const N=1+edges.reduce((s,[i,j])=>s+v[i]*v[j],0)-v.reduce((s,x,i)=>s+x*(deg[i]-1),0)+R*(p-1)+p*(q-1);
const F=Array(N+10).fill(0);F[0]=1;
const term=(d)=>{for(let i=F.length-1;i>=d;i--)F[i]-=F[i-d];};
const div=(d)=>{for(let i=d;i<F.length;i++)F[i]+=F[i-d];};
term(1);
for(const [i,j] of edges)term(v[i]*v[j]);
for(let i=0;i<4;i++)for(let j=1;j<deg[i];j++)div(v[i]);
term(R*p);div(R);term(p*q);div(p);
if(F[N]!==1||F.slice(N+1).some(Boolean))throw Error("degree");
const h=Array(10).fill(0);for(const j of cycle){h[j]++;h[j+1]++;}
const out=Array.from(F,(_,i)=>h.reduce((r,c,j)=>r+c*(F[i-j]||0),0));
if(out.some(i=>i<0)||out.at(-1)!==1)throw Error("positivity");
console.log({degree:N,resetDegree:N+9,orientationDegree:N+Math.min(...v)-1});
```

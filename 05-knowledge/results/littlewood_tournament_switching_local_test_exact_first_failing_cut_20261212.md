# The exact first failure of bounded-size switching tests

December 12, 2026. The [second-star parity split](https://github.com/eliottcassidy2000/math/commit/9fcb6249f334292bbfdda5195220826eef6ddd71) shows that two hubs can jointly cut away flips even when each singleton switch fails. This is the first member of a strict, quantitative hierarchy of switching tests.

**Theorem.** Fix r≥2 and n≥8r+8. Except for r=2 and even n, the smallest raw edit support that passes every vertex-switch test on fewer than r vertices but can still be improved by a switch on r vertices is
```
s = floor(r(n−r)/2)+1.
```
This budget is forced even if “r” is replaced in the second clause by “r or more” (measure a cut on its smaller side). The constructions below have optimal quotient distance `r(n−r)−s`; allowing global reversal does not lower it. In the exceptional case, a pair switch can never improve a support passing all singleton tests, at any budget.

## Capacity bound and a sharp two-level construction

Write δS for the cut of a vertex set S. Switching changes the number of flipped arcs by |δS|−2|F∩δS|. A switch with smaller side size at least r has |δS|≥r(n−r), so it cannot improve if |F|≤floor(r(n−r)/2).

For the witness, choose r hubs H, and use only edges from hubs into a common complement of m=n−r available leaves. Put L=floor(m/2), and attach each hub to the first L or L+1 leaves of that complement. The leaf degrees never exceed r.

- If m is odd, give L+1 edges to floor(r/2)+1 hubs, and L edges to the rest. This makes the total exactly s. The maximum degree is L+1. For any set S of t≤r−1 vertices we have n−t≥m+1=2(L+1); hence `|F∩δS|≤t(L+1)≤|δS|/2`.
- If m is even and r≥3, give one hub L+1 edges and every other hub L. Again this makes exactly s edges. All vertices other than the high hub have degree at most L. Thus `|F∩δS|≤tL+1` for t≥1, while `|δS|/2=tL+t(r−t)/2≥tL+1` throughout 1≤t≤r−1.

All chosen edges cross H, so switching H removes exactly 2s−rm edits (one or two). No r-vertex switch can remove more, and cut capacity at r+1 is already larger than 2s, so no larger cut improves anything. A representative obtained by reversal and a switch differs on the complement of a cut, whose size is at least binom(n,2)−floor(n²/4)≥2s in the stated n range. Its symmetric difference with F therefore cannot have size below s. These observations certify the claimed optimum, not merely some improvement.

For the exceptional even-order pair, singleton tests impose d(v)≤(n−2)/2. The number of selected crossing edges of any two-vertex cut is at most the sum of its two degrees, hence at most n−2, exactly half the cut size. A pair cannot improve. In odd order the r=2 witness consists of two saturated nonadjacent hubs, giving precisely the obstruction seen in the edit-shell work (no assertion about their quartic weight being optimal at that quotient radius).

## When is the local minimum strict?

At this same minimal budget every smaller switch can be made **strictly uphill** when m is even and r≥4, or m is odd and r≥5. In the even-complement branch, t(r−t)≥r−1>2 for every smaller nonempty cut. In the odd-complement branch the degree bound is already strict for t≤r−2. For t=r−1, only floor(r/2)+1<r−1 vertices have degree L+1 when r≥5; all other vertices have degree at most L in our construction. This makes the last smaller-cut check strict as well.

These small parity exclusions at the threshold are necessary. Any improving r-cut at this first budget must contain all selected edges across it, since only s selected edges exist. With m even and r=3, some hub has degree at least L+1, already the singleton half-cut (so singleton ties are unavoidable). With m odd and r=2 the same argument uses total 2L+2. With m odd and r=3 or 4, all but the lowest-degree hub have degree sum at least (r−1)(L+1), since the total is rL+r−1 and the lowest degree is at most L. Those r−1 hubs form a cut with exactly that half-capacity. Passing all smaller tests therefore entails a tie. Strict local minimality cannot be inferred from merely checking for improving cuts in these boundary cases.

## Exact replay

The following tests 5 examples in both parity branches and enumerates 226711 smaller or equal vertex cuts. The capacity proof handles all orders and all greater cuts.

```js
function verify(){
let cases=0,cuts=0;
for(let r=2;r<=4;r++)for(let n=8*r+8;n<=8*r+9;n++){
 const m=n-r,t=Math.floor(m/2),q=m%2?Math.floor(r/2)+1:1;
 if(r===2&&m%2===0)continue;
 const E=Array.from({length:r},(_,i)=>t+Number(i<q));
 const deg=Array.from({length:n},(_,v)=>v<r?E[v]:E.filter(d=>v-r<d).length);
 const s=E.reduce((a,x)=>a+x,0);
 if(s!==Math.floor(r*m/2)+1)throw Error("budget");
 const F=(i,j)=>i<r&&j>=r&&j-r<E[i];
 function go(S,v,K){
  if(S.length===K){
   let x=S.reduce((a,i)=>a+deg[i],0);
   for(let i=0;i<K;i++)for(let j=i+1;j<K;j++)x-=2*Number(F(S[i],S[j]));
   const gain=2*x-K*(n-K);
   if(K<r&&gain>0||K===r&&gain>2*s-r*m)throw Error("gain");
   if(S.every((v,i)=>v===i)&&K===r&&gain!==2*s-r*m)throw Error("hub");
   cuts++;return;
  }
  for(let i=v;i<=n-(K-S.length);i++)go([...S,i],i+1,K);
 }
 for(let K=1;K<=r;K++)go([],0,K);
 cases++;
}
return {cases,cuts};
}
console.log(verify());
```

This is a strict hierarchy of bounded-size operations in a finite switching problem. It is useful as a negative control for local-to-global reasoning; it is not a polynomial-hierarchy separation.

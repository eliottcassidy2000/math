# 207 is the unique one-value repair at prime 199

In the [37 unsafe nine-gap tapes at 199](https://github.com/eliottcassidy2000/math/blob/6f82991a3fcd8f6fb532e80512cf660912379e7a/research/riemann-gilbreath-prime-199-nine-gap-unsafe-cones.md), every tape contains the same composite endpoint **207=9·23**. No other endpoint is common to all 37, so banning 207 is the unique single-value guard. The only single-prime whole-wheel guards are **3 and 23**. This remains true on the 28 bad tapes that end at the actual ninth prime 257, rather than merely at or before it.

The common endpoint changes rank: it occurs at ranks 1, 3 and 4. Accordingly **two fixed ranked prime tests** are necessary; there are 14 minimum pairs. Four of those can read just one rank with a two-prime wheel: at rank 1 use {3,7} or {3,29}, and at rank 4 use {3,11} or {3,19}. The least squarefree one-rank modulus is therefore **21**, tested for coprimality at rank 1. This does not mean a single ranked *prime* test is enough. It allows either factor of the composite modulus to trigger rejection.

The proof takes the three residual simplices and four singleton tapes in the pinned census, converts each to cumulative endpoints, and checks its finite list of possible rejection tests. Each test is a vertex of a hitting problem. We enumerate every minimum bank by branching on one uncovered tape; selecting a guard removes the entire tape, not just its composite endpoint. Because the list contains all unsafe tapes and no safe-tape restrictions are required beyond not rejecting the true prime list, the result is exact in each of the specified menus. It is a one-prefix certificate, not a prime renewal bound.

## Replay based on the complete pinned list

```js
const X=[];
for(const [a,m] of [[[1,1,1,1],19],[[2,1,1,1],19],[[4,1,1,1],17]]){
 function go(x,s){if(x.length===9){X.push(x);return}
  for(let g=x.length===4?m:1;g<=s-(8-x.length);g++)go(x.concat(g),s-g);
 }
 go(a,29-a.reduce((s,x)=>s+x,0));
}
X.push([1,1,1,1,1,1,1,1,20],[1,1,1,1,1,1,1,1,21],
       [1,2,1,1,2,1,1,1,19],[2,1,1,1,2,1,1,1,19]);
const R=X.map(x=>{let p=199;const T=x.map(g=>p+=2*g);return {T,p};});
function factors(v){let z=v,a=[];for(let q=3;q*q<=z;q+=2)
 if(z%q===0){a.push(q);while(z%q===0)z/=q;}
 if(z>1&&z<v)a.push(z);return a;
}
function cover(V){
 let n=99,sol=new Set();
 function go(S,T){if(T.length>n)return;if(!S.length){if(T.length<n){n=T.length;sol.clear();}
   sol.add(T.slice().sort().join());return;}
  const a=S.slice().sort((x,y)=>x.length-y.length)[0];
  for(const x of a)go(S.filter(b=>!b.includes(x)),T.concat(x));
 }
 go(V,[]);return [n,[...sol].sort()];
}
for(const exact of [false,true]){
 const T=R.filter(r=>!exact||r.p===257).map(r=>r.T);
 if(T.length!==(exact?28:37))throw Error("tape count");
 const a=cover(T.map(t=>t.filter(x=>factors(x).length).map(String))),
       p=cover(T.map(t=>t.flatMap(factors).map(String))),
       q=cover(T.map(t=>t.flatMap((x,i)=>factors(x).map(q=>q+"@"+(i+1)))));
 if(JSON.stringify(a)!=='[1,["207"]]'||JSON.stringify(p)!=='[1,["23","3"]]'||
    q[0]!==2||q[1].length!==14)throw Error("guard optima");
 const oneRank=q[1].filter(s=>{const [a,b]=s.split(",");return a.split("@")[1]===b.split("@")[1]});
 if(oneRank.join(";")!=="11@4,3@4;19@4,3@4;29@1,3@1;3@1,7@1")throw Error("one-rank banks");
}
```

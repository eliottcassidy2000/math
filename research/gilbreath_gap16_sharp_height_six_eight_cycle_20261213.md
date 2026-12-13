# Raw gap cap 16: the sharp height-six cutoff, with an 8-cycle lift

2026-12-13. For consecutive primes above 19 and raw gaps at most 16,
the normalized array loses height 7 by depth 2 and height 6 by depth 34.
There is an all-prime-wheel admissible depth-33 witness for height 6,
so the second bound is as sharp as a congruence-sieve bound can be.
This does not give a binary cutoff.

Write g=(gap/2)-1 and let D denote adjacent absolute differences.
For an H-capped cone, a maximum-H apex has an entirely {0,H} top
(see the [cap-twelve proof](https://github.com/eliottcassidy2000/math/commit/d5072aa2c1f2974c65b5a160aa416be0b171bfd7)).
On the raw row the H=7 extremes are gaps 2 and 16. Modulo 3 their
nonzero residues are opposite, so they must alternate on a prime tape.
Three such gaps have identical first and third normalized values;
their second absolute difference is zero. Thus depth 2 is capped by 6.
The first-cut bound is sharp at actual consecutive primes 1931,1933,1949.

## What the 6-height strip remembers

Row one cannot contain a 6: its two possible parent pairs (0,6) and
(1,7), up to reversal, would give consecutive raw steps with the same
nonzero residue modulo 3. A row-two strip in {0,6} containing a 6
therefore forces its entire row-one ancestor to lie in {1,7}: a 6
requires 1 and 7, and a zero transmits the existing height unchanged.
Equivalently the top normalized tape is a nearest-neighbor walk on
the cycle 0--1--2--3--4--5--6--7--0. Mark a step exactly when it crosses
the edge between 0 and 7. Along that strip, row two is 6 times the
first binary difference of these wrap marks, and all later heights
use the Lucas read on the same marked walk. The residue wheel and
the edge mark cannot be replaced by independent marginal statistics.

## Exact count

On the wheel through 17, use state (current residue, last two gaps).
Append each possible normalized gap, emit its exact row-two value,
and keep only edges emitting 0 or 6. There are 579,040 valid states
and the graph is acyclic. Its longest path emits 37 cells, so depth 39
and beyond cannot have height 6. For depths 33 through 38, the exact
Lucas filter and the final mod-19 support test give:

| depth | named starts on 17-wheel with apex 6 | after mod 19 |
|---:|---:|---:|
| 38 | 2 | 0 |
| 37 | 2 | 0 |
| 36 | 2 | 0 |
| 35 | 6 | 0 |
| 34 | 4 | 0 |
| 33 | 8 | 2 |

The last pair is one word up to reversal. A witness is the normalized
word `7076543456767654345670765434567654`; it has 35 offsets in span
406, and exact depth-33 apex 6. Its offsets omit a class at every prime
through 31, covering every necessary prime since there are just 35
offsets. This can be conditionally realized as consecutive primes by
Dickson plus the standard CRT assignments of composite skipped labels,
but no such unconditional realization is asserted.

## Replay

```js

function wheel2(primes,m=7,d=6){
 const W=primes.reduce((a,b)=>a*b,1),U=new Uint8Array(W),Q=(m+1)**2;
 for(let x=1;x<W;x+=2)if(primes.every(p=>x%p))U[x]=1;
 const out=new Uint8Array(Q*(m+1));
 for(let c=0;c<Q;c++){let a=[Math.floor(c/(m+1))%(m+1),c%(m+1)];for(let x=0;x<=m;x++){let b=a.concat(x);while(b.length>1)b=b.slice(1).map((y,i)=>Math.abs(y-b[i]));out[c*(m+1)+x]=b[0];}}
 const seen=new Uint8Array(W*Q),len=new Int16Array(W*Q);let cycle=false, max=0,n=0, hotMax=-1,pathCount=0,start=null;
 function go(u,c){const i=u*Q+c;if(seen[i]===2)return len[i];if(seen[i]===1){cycle=true;return 0;}
  seen[i]=1;n++;let t=0;for(let x=0;x<=m;x++){const v=(u+2*(x+1))%W,y=out[c*(m+1)+x];if(U[v]&&(y===0||y===d))t=Math.max(t,1+go(v,(c*(m+1)+x)%Q));}seen[i]=2;return len[i]=t;}
 for(let u=1;u<W;u+=2)if(U[u])for(let c=0;c<Q;c++){let v=u,cc=c,ok=true;for(let j=0;j<2;j++){v=(v+W-2*(1+cc%(m+1)))%W;cc=Math.floor(cc/(m+1));if(!U[v]){ok=false;break;}}if(ok){const l=go(u,c);if(l>max){max=l;start=[u,c];}}}
 
 const report=[];let hits=[];if(!cycle)for(let r=max;r>=32;r--){
   hits=[];const mask=r-1;
   function dfs(u,c,left,par,g0,a){
     if(left===0){if(par)hits.push([g0,a]);return;}
     for(let x=0;x<=m;x++){const v=(u+2*(x+1))%W,y=out[c*(m+1)+x],z=(c*(m+1)+x)%Q;
       if(U[v]&&(y===0||y===d)&&len[v*Q+z]>=left-1)dfs(v,z,left-1,par^+(y===d&&((r-left)&mask)===(r-left)),g0,a.concat(x));}
   }
   for(let u=1;u<W;u+=2)if(U[u])for(let c=0;c<Q;c++)if(len[u*Q+c]>=r){
     let a=[Math.floor(c/(m+1))%(m+1),c%(m+1)];
     const g0=(u-a.reduce((z,x)=>z+2*(x+1),0)+W)%W;
     dfs(u,c,r,0,g0,a);
   }
   const counts=[17,19,23,29,31,37,41].map(Q=>hits.filter(([u,g])=>{const A=[0];for(const x of g)A.push(A.at(-1)+2*(x+1));return [19,23,29,31,37,41].filter(p=>p<=Q).every(p=>new Set(A.map(x=>x%p)).size<p);}).length);report.push([r+1,counts]);
 }
 return {primes,W,m,d,cycle,max,n,start,report};

}
const A=wheel2([2,3,5,7,11,13,17]);
const D=[[38,2,0],[37,2,0],[36,2,0],[35,6,0],[34,4,0],[33,8,2]];
if(A.cycle||A.n!==579040||A.max!==37||
  JSON.stringify(A.report.map(([t,z])=>[t,z[0],z[1]]))!==JSON.stringify(D))
  throw Error("wheel mismatch");
let g=[..."7076543456767654345670765434567654"].map(Number),P=[0];
for(const x of g)P.push(P.at(-1)+2*(x+1));
while(g.length>1)g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));
if(P.length!==35||P.at(-1)!==406||g[0]!==6||
  [2,3,5,7,11,13,17,19,23,29,31].some(p=>new Set(P.map(x=>x%p)).size===p))
  throw Error("witness mismatch");
console.log(A.report);
```

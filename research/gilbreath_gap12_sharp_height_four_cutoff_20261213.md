# Raw gap cap 12: height 4 disappears at depth 28

2026-12-13. The bound holds for all consecutive-prime cones whose
starting primes exceed 17 and whose raw gaps are at most 12. It is
sharp among all finite prime-wheel admissibility tests: there is one
admissible depth-27 cone with apex 4 (in fact the replay finds multiple
witnesses). No claim is made about a binary cutoff at cap 12 or
unrestricted Gilbreath.

## First drop without enumeration

Write g_i=(p_(i+1)-p_i)/2-1, so the initial cap is 5. For an array
capped by H, a maximum-H apex requires every top entry in its cone
to lie in {0,H}. Here is a convenient proof. H in the next row
requires parents 0 and H. At either boundary of a run of intermediate
heights, the next row cannot have H, but is still intermediate
(the difference of an intermediate parent and an extreme parent).
Therefore if at least one intermediate cell was present, some
intermediate survives on each nonempty subsequent row: for a finite
row entirely intermediate all differences are <H, and if those
differences are all zero the peak disappears just as permanently.
More precisely, a run of intermediate cells with a boundary against an
extreme produces an intermediate at that boundary; if all current
cells are intermediate or zero then no H is present at all. This proves
the claim by induction on the cone. Once the top row is all {0,H},
its scaled parity evolution is exactly (1+S)^t. For H=5, the required
raw gaps 2 and 12 both advance by 2 mod 5, so four successive such gaps
are impossible above prime 5. Consequently row 3 is capped by 4.

## Second drop with the marked wheel

After row 3, a height-4 apex requires its entire row-3 ancestor strip
to consist of {0,4}, with the Lucas XOR of its scaled strip equal
to one. A state is the current right-hand residue and the last
three normalized gaps. Appending another gap emits the exact row-3
value computed on the four-gap window. Retain only edges emitting
0 or 4. The state has the actual ordered gaps, so all the comparison
signs are already synchronized.

| wheel through | states | max row-3 strip length | last possible height-4 depth |
|---:|---:|---:|---:|
| 11 | 5,537 | 32 | 32 |
| 13 | 50,218 | 26 | 28 |
| 17 | 654,184 | 25 | 27 |

Last depth equals emitted strip length plus two, where the longest
strip counted must pass the Lucas XOR. All three graphs are acyclic.
The 17-wheel therefore rules out height 4 by row 28, after which no
higher value can return. This is the cap-12 analog of the first two
drops on the [cap-10 wheel](https://github.com/eliottcassidy2000/math/commit/e0040eb529a85e426af519ca8388a5c07355db0b).

## Sharpness as a sieve statement

The normalized 28-gap word `0543432101232105434501234343` has depth-27
apex 4 and label span 200. Its 29 label offsets miss a class at every
prime through 29 (and no prime above 29 can be covered). Tested directly
on differences, not inferred from admissibility. If Dickson's prime
tuples conjecture is assumed, a fixed CRT progression can make every
skipped offset composite without spoiling admissibility of the prescribed
29 primality tests: choose distinct auxiliary primes larger than the
span, one per skipped odd offset, and use a new residue at each.
This gives a conditional consecutive-prime witness, not an unconditional
one.

## Replay

```js

function wheel3(primes,m=5,d=4){
 const W=primes.reduce((a,b)=>a*b,1),U=new Uint8Array(W),Q=(m+1)**3;
 for(let x=1;x<W;x+=2)if(primes.every(p=>x%p))U[x]=1;
 const out=new Uint8Array(Q*(m+1));
 for(let c=0;c<Q;c++){let a=[Math.floor(c/(m+1)**2),Math.floor(c/(m+1))%(m+1),c%(m+1)];for(let x=0;x<=m;x++){let b=a.concat(x);while(b.length>1)b=b.slice(1).map((y,i)=>Math.abs(y-b[i]));out[c*(m+1)+x]=b[0];}}
 const seen=new Uint8Array(W*Q),len=new Int16Array(W*Q);let cycle=false, max=0,n=0, hotMax=-1,pathCount=0,start=null;
 function go(u,c){const i=u*Q+c;if(seen[i]===2)return len[i];if(seen[i]===1){cycle=true;return 0;}
  seen[i]=1;n++;let t=0;for(let x=0;x<=m;x++){const v=(u+2*(x+1))%W,y=out[c*(m+1)+x];if(U[v]&&(y===0||y===d))t=Math.max(t,1+go(v,(c*(m+1)+x)%Q));}seen[i]=2;return len[i]=t;}
 for(let u=1;u<W;u+=2)if(U[u])for(let c=0;c<Q;c++){let v=u,cc=c,ok=true;for(let j=0;j<3;j++){v=(v+W-2*(1+cc%(m+1)))%W;cc=Math.floor(cc/(m+1));if(!U[v]){ok=false;break;}}if(ok){const l=go(u,c);if(l>max){max=l;start=[u,c];}}}
 
 const hits=[];if(!cycle)for(let r=max;r>=1&&hits.length===0;r--){
   const mask=r-1;
   function dfs(u,c,left,par,g0,a){
     if(left===0){if(par)hits.push([g0,a]);return;}
     for(let x=0;x<=m;x++){const v=(u+2*(x+1))%W,y=out[c*(m+1)+x],z=(c*(m+1)+x)%Q;
       if(U[v]&&(y===0||y===d)&&len[v*Q+z]>=left-1)dfs(v,z,left-1,par^+(y===d&&((r-left)&mask)===(r-left)),g0,a.concat(x));}
   }
   for(let u=1;u<W;u+=2)if(U[u])for(let c=0;c<Q;c++)if(len[u*Q+c]>=r){
     let a=[Math.floor(c/(m+1)**2),Math.floor(c/(m+1))%(m+1),c%(m+1)];
     const g0=(u-a.reduce((z,x)=>z+2*(x+1),0)+W)%W;
     dfs(u,c,r,0,g0,a);
   }
   if(hits.length)return {primes,W,m,d,cycle,max,n,last:r+2,examples:hits.slice(0,40),count:hits.length};
 }
 return {primes,W,m,d,cycle,max,n,start};

}
for (const P of [[2,3,5,7,11],[2,3,5,7,11,13],[2,3,5,7,11,13,17]]) console.log(wheel3(P));
const g=[..."0543432101232105434501234343"].map(Number), A=[0];
for (const a of g) A.push(A.at(-1)+2*(a+1));
let row=g;
while(row.length>1)row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
if(A.length!==29||A.at(-1)!==200||row[0]!==4||
   [2,3,5,7,11,13,17,19,23,29].some(p=>new Set(A.map(x=>x%p)).size===p))
   throw Error("witness mismatch");
```

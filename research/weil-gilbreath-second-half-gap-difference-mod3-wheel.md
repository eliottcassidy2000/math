# Runs divisible by 3 in the second difference of the half-gaps

Extend [Littlewood's mod-3 first-difference wheel](https://github.com/eliottcassidy2000/math/blob/ef6635564cb07af403983e4c193bf6d2eefee04e/research/littlewood-gilbreath-divisible-rail-sharp-wheel-cutoffs.md). Start with positive half-gaps g_i between consecutive odd primes, and apply the adjacent absolute difference twice. A run of L consecutive entries divisible by 3 in this **second half-gap difference row** comes from L+2 consecutive half-gaps.

| Half-gap cap H | Exact all-prime-admissible maximum run | Longest observed through 100 million | First observed start |
|---:|---:|---:|---:|
|3|3|3|31|
|4|10|7|55,793|
|5|29|9|21,557|
|6|30|10|128,939|
|7|57|12|128,939|
|8|at most 177|13|128,923|
|9|at most 177|13|128,923|

The upper bounds are valid for actual prime blocks starting above 17. The cap-three bound is attained by the actual consecutive primes 31,37,41,43,47,53. The observed column is a finite scan, with starts above 11, not an actual-prime attainment claim for the other all-prime maxima. In particular the cap-eight witness from 128,923 to 129,049 has half-gaps
```
8,1,5,4,5,1,5,1,2,3,4,5,6,7,6
```
and its second differences are 3,3,0,3,0,0,3,0,0,0,0,0,0.

## Why a finite wheel works one row deeper

Write a_i=|g_(i+1)−g_i|. The congruence |a_(i+1)−a_i|=0 mod 3 says exactly that consecutive a_i have the **same** residue. So retain the common c∈{0,1,2} and the last actual half-gap g: the next gap h is allowed when |g−h|≡c mod 3. In a wheel W keep the left prime phase a in half-gap coordinates as well. A state (g,a) is admissible iff a,a+g are units mod W. Its next state is (h,a+g). This is exact for a chosen wheel and includes different raw gap residues. The exact longest path on the wheel follows by topological dynamic programming once acyclicity is checked for these parameters.

For H=3,…,7, the replay enumerates all paths that could meet or improve the running best. At every prefix, a prime outside the wheel which has already lost all possible starting phases can never be rescued by appending gaps. For a surviving path no larger prime than its number of sites can be exhausted; CRT combines the local nonempty start registers. For H=8,9 only the through-17 wheel ceiling is asserted: the three path lengths in gaps are (13,179,39) and (63,179,40), respectively, so subtract two. These are finite cap- and depth-specific results, not a uniform estimate over all prime gap rows.

The [near-top cycle census](https://github.com/eliottcassidy2000/math/blob/309671fcf0701799bf61936f8c3f8193b31ad246/research/weil-gilbreath-cycle-wheel-exact-caps-fourteen-to-twenty-nine.md) supplies the irreversible prefix pruning, but the state transitions here test divisibility rather than an apex. The [two-loss wheel](https://github.com/eliottcassidy2000/math/blob/a6315ec8d251d4f09f82b5c417dc8c822344fd55/research/weil-gilbreath-two-loss-all-prime-wheel-depth-eleven.md) likewise distinguishes conditional start marks from actual primes. The [mod-15 seam](https://github.com/eliottcassidy2000/math/blob/9f662a0153f98cca05fc6842bf12cd702c859989/research/weil-gilbreath-single-seam-exact-mod15-nested-wheel.md) is a contrasting case where large primes no longer matter.

## Exact replay

The first function enumerates and filters for the all-prime maxima; the second independently scans actual primes. The large-wheel upper bound can also be reproduced by using only the acyclic longest-suffix calculation, without running the subsequent all-prime enumeration.

```js
function rail(H,c,W){
const good=Uint8Array.from({length:W},(_,a)=>{let b=W;while(b){let t=a%b;a=b;b=t;}return +(a===1);});
const S=[],E=new Map,L=new Map,seen=new Set;
for(let g=1;g<=H;g++)for(let a=0;a<W;a++)if(good[a]&&good[(a+g)%W])S.push((g-1)*W+a);
for(let x of S){const g=1+Math.floor(x/W),a=(x%W+g)%W;E.set(x,Array.from({length:H},(_,i)=>i+1).filter(h=>Math.abs(g-h)%3===c&&good[(a+h)%W]).map(h=>(h-1)*W+a));}
function length(x){if(L.has(x))return L.get(x);if(seen.has(x))throw Error("cycle");seen.add(x);let n=1;for(let h of E.get(x))n=Math.max(n,1+length(h));seen.delete(x);L.set(x,n);return n;}
for(let x of S)length(x);S.sort((x,y)=>L.get(y)-L.get(x));
const prime=q=>{for(let d=2;d*d<=q;d++)if(q%d===0)return false;return q>=2};
const M=S.length?L.get(S[0]):0,P=[];for(let p=3;p<=M+1;p+=2)if(prime(p)&&W%p)P.push(p);
let a=[],best=0,wit=[],tag=0,phase=0;
function visit(x){if(a.length+L.get(x)<best)return;
 a.push(1+Math.floor(x/W));
 let pass=true;
 for(let p of P){if(p>a.length+1)break;let b=0,V=new Set([0]);for(let v of a){b=(b+v)%p;V.add(b);if(V.size===p){pass=false;break;}}if(!pass)break;}
 if(pass){if(a.length>best){best=a.length;wit=a.slice();tag=0;}if(a.length===best)tag++;for(let h of E.get(x))visit(h);}
 a.pop();
}
for(let x of S){if(L.get(x)<best)break;phase=x;visit(x);}
return {H,c,W,M,best,depth2:Math.max(0,best-2),tag,wit};
}
function scan(X,caps){const A=new Uint8Array((X>>1)+1);for(let p=3;p*p<=X;p+=2)if(!A[p>>1])for(let x=p*p;x<=X;x+=2*p)A[x>>1]=1;let prev=0,gprev=0;
const D=caps.map(H=>({H,best:0,count:0,run:0,last:-1,first:0,beg:0,end:0}));
for(let q=3;q<=X;q+=2)if(!A[q>>1]){if(!prev){prev=q;continue;}const g=(q-prev)/2;for(let r of D){
 if(prev<=11||g>r.H){r.run=0;r.last=-1;continue;}
 if(!r.run){r.run=1;r.beg=prev;r.last=-1;continue;}
 const c=Math.abs(g-gprev)%3;
 if(r.last===c||r.run===1)r.run++;else{r.run=2;r.beg=prev-2*gprev;}
 r.last=c;
 const u=r.run-2;if(u>r.best){r.best=u;r.count=1;r.first=r.beg;r.end=q;}else if(u===r.best&&u>0)r.count++;
 }gprev=g;prev=q;
}return D.map(({H,best,count,first,end})=>[H,best,count,first,end]);}
for(let [H,W,want] of [[3,105,3],[4,105,10],[5,1155,29],[6,1155,30],[7,15015,57]]){
 let z=Math.max(...[0,1,2].map(c=>rail(H,c,W).depth2));
 if(z!==want)throw Error([H,z]);
}
const got=scan(100000000,[3,4,5,6,7,8,9]).map(v=>v[1]);
if(got.join()!=="3,7,9,10,12,13,13")throw Error(got);
```

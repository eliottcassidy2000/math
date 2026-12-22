# Strongly-fresh three-shore Collatz joins: exact mean 21 and degree floor((K-12)/7)

2026-12-22. Extends [Erdos's exact seam18 and amortized39/2](https://github.com/eliottcassidy2000/math/blob/c72cf38abb72fab48aad9aa93d6be79eee63dcf4/research/erdos-principia-collatz-three-shore-exact18-seam-amortized39-2.md) and [Weil's first K12 persistent triple](https://github.com/eliottcassidy2000/math/blob/b49197f9ed773afeaee25c4a171a0c96dbb46b17/research/weil-principia-collatz-three-shore-fresh-joint-wait-barrier.md). Scope: equal total extra marks K per shore and THREE distinct last odd valuations. This is not ordinary three-word fibers. [Principia INV-03](https://github.com/PrincipiaMathOrg/collatz/blob/510467f1350a1c5076a11d21118dc9fefcee12b7/agent-code/collatz-frontier/proof_skeletons.md#sk-inv-stationary-inverse-fiber-extinction) remains read-only and open.

**Theorem:** the eventual polynomial count of strongly-fresh unordered triples has degree exactly floor((K-12)/7) for every K>=12, and is eventually zero for K<12 as previously certified. The exact amortized seam price is 21 aggregate marks.

## 1. Global potential through a short list of additional rows

Sorted gaps s=(x,y) are positive integers. Define phi by
```
phi(2,2)=-3
phi(1,2)=phi(3,1)=phi(2,3)=-2
phi(2,1)=phi(1,3)=phi(3,2)=-1
phi(other)=0.
```
For any joint-zero seam with no interior joint zero and aggregate marks B,
```
B >= 21 + phi(next)-phi(prev).
```
Proof: the published complete B<=20 table satisfies this directly. If phi(prev)=0 and B>=21 it holds because phi(next)<=0. If B>=24 it holds from the range [-3,0]. Thus the ONLY new computation needed is B<=23 from the seven negative-potential states. Project to the three pair paths, allowing every interior pair-zero return, then test the common integral carries with those mark allocations. This costs 7,347,515 pair states, 209 candidates, and 3,872,497 direct simultaneous states. The complete target table (each listed target corresponds to one feasible allocation, except where noted):
```
initial B      terminal gaps
(2,2)   21     (2,2)
        22     (1,2),(3,1),(2,3)
        23     (2,1),(1,3),(3,2)
(1,2)   20     (2,2)
        21     (1,2),(3,1),(2,3)
        22     (2,1),(1,3),(3,2)
        23     (2,2) twice
(2,1)   22     (2,2)
        23     (1,2),(3,1),(2,3)
(1,3)   22     (2,2)
        23     (1,2),(3,1),(2,3)
other initial states in the seven-state list: no seams through23.
```
Every row satisfies the potential. Note that the minimum-cost self-loop at (2,2) has actual charge21; the mean bound is attained.

## 2. Exact boundary price

First joint zero: the exact search through aggregate32, starting equal counts0 and first marks strictly increasing, visits 3,764,554 states (excluding terminal zeros). All successful sorted gaps by cost:
```
30 : (2,2)
31 : (1,2),(3,1),(2,3)
32 : (2,1),(1,3),(3,2)
```
Thus first cost minus phi(first) is at least33. For larger first costs this is automatic. At last joint zero sorted counts (c,c+x,c+x+y), the terminal equalization requires at least x+2y extra marks. By inspection x+2y+phi(x,y)>=3 for all positive gaps, including every negative-potential state. Therefore with L>=1 joint wait sites,
```
3K >= (first cost - phi(first)) + 21(L-1) + (exit cost + phi(last))
   >= 33 + 21(L-1) + 3 = 21L+15.
L <= floor((K-5)/7).
```
Because paid cores are finite for fixed K, their free idle slots give degree at most L-1=floor((K-12)/7). This sharpens both the older slope and the endpoint constant.

## 3. Literal optimal growing family on all budgets

At normalized joint zero (0,2,4), the unique cost21 allocation (11,7,3) returns to sorted gaps (2,2), reversing the three named shores:
```
[[4,0,0],[3,0,0],[1,0,0],[1,3,1],[1,1,0],[0,0,0],[0,1,0],[1,1,1],[0,0,0],[0,1,0],[0,0,0],[0,0,1]]
```
There is no interior simultaneous zero. Each repetition adds exactly7 to the maximum count, and reverses which shore has that count. Start with Weil's distinct-last-valuation prefix ending (12,10,8); repeat the above seam m times in the current sorted shore order. The new sorted consumed counts are (8+7m,10+7m,12+7m). Equalize to K=12+7m by the final additions 4,2,0 in sorted order. For K=12+7m+h, 0<=h<=6, add h on every shore of the last reverse edge. This common offset cancels and does not affect preceding joint zeros. Scaling the carry by a common power of 2 preserves integrality because all denominators are powers of 3. The terminal carries remain nonzero and distinct; all first reverse valuations remain distinct.

There are L=m+1 named free-wait sites. Distributing arbitrarily many common idle steps over these distinct sites produces distinct formal word triples with actual positive odd predecessors (the common endpoint residue criterion). Thus the eventual degree is at least m; together with L's upper bound it is exactly floor((K-12)/7). The construction proves this for EVERY K>=12, not just a progression.

At K19 with no inserted waits, r=24, one literal endpoint is 28664087970203, with distinct positive predecessors 892725269899701, 892725269899709, 892725269899711. The order reversal does not lose the actual labels. At K26 with r=36 the predecessor gap set is still {2,8,10}. Padding the last reverse edge by h scales all these gaps by 2^h. The full verification recomputes each exact accelerated exponent and common odd endpoint, rather than just the formal carry relation.

The previous uniform rarity argument also improves for r>=K^2 using L<=K/7: fraction of actual conditional residue words in strongly-fresh triples <=min(1,(C K^(31/14)/r^(6/7))^K), in particular K=o(r^(12/31)). This follows from the earlier core bound C^K K^(3K/2-L+1), free-wait extension (r/K)^L, and word count >=(r/K)^K. It still does not control the trajectory of an arbitrary seed.

## Archive bridges
- [April alternating tournament tiling cancellation](https://github.com/eliottcassidy2000/math/commit/bf5103fe177f9150d428e135e32133d1aa8beb6f): a named reflection and alternation preserve the relevant read; here the seam reverses the three physical shore labels every time, while preserving positive gap sizes.
- [November triple reentry interfaces](https://github.com/eliottcassidy2000/math/commit/5f23e3edd8d0684e151aa8ddefb9b5d77a670190): scalar ternary return roots do not establish common-source reentry. In the current seam we verify two simultaneous integer carries and a common positive endpoint.
- [July cluster-clock additive pack lemma](https://github.com/eliottcassidy2000/math/commit/21cbacec106857822ea42ccc9d18cd92a3db4737): the additive clock prices repeated actual packets, not an unmarked average; here the exact potential plus one physical repeating packet gives the sharp slope.

## Exact replay (selective seam and boundary)

The seam code searches only the seven negative-potential initial states; the B<=20 global table is the cited earlier exhaustive certificate.
```js
function seam(Bmax,starts,cap=Bmax-1){
 const K=44, W=Array.from({length:2*cap+8},(_,a)=>Array.from({length:cap+1},(_,u)=>2**(K-a)-2**(K-a-u)));
 let pairs=[...new Set(starts.flatMap(([x,y])=>[x,y,x+y]))],tables=new Map,pairStates=0;
 for(let gap of pairs){
 let seen=Array.from({length:cap+1},()=>Array.from({length:cap+1},()=>new Set)),out=new Set,ct=0;
 function go(a,b,c){let T=a+b,ss=seen[a][b];if(ss.has(c))return;ss.add(c);ct++;if(c===0&&T&&a!==b+gap)out.add(a+","+b);
 let va=W[a],vb=W[b+gap];for(let u=0;u<=cap-T;u++)for(let v=0;v<=cap-T-u;v++){if(!u&&!v&&!c)continue;let x=c+vb[v]-va[u];if(x%3===0)go(a+u,b+v,2*x/3)}}
 go(0,0,0);tables.set(gap,out);pairStates+=ct;
 }
 const w=(a,u)=>W[a][u];let cand=[],surv=[],states=0;
 for(let [x,y] of starts)for(let B=1;B<=Bmax;B++)for(let a=1;a<B-1;a++)for(let b=1;b<B-a;b++){let c=B-a-b;if(!tables.get(x).has(a+","+b)||!tables.get(y).has(b+","+c)||!tables.get(x+y).has(a+","+c))continue;let f=[a,x+b,x+y+c];if(new Set(f).size<3)continue;cand.push([B,x,y,a,b,c])}
 for(let row of cand){let[B,x,y,a,b,c]=row,fin=[a,x+b,x+y+c],memo=new Set(),ans;
 function go(A,d,e,path){if(path.length&&d===0&&e===0){if(A.every((v,i)=>v===fin[i])){ans=path;return true}return false}let k=A.join()+","+d+","+e;if(memo.has(k))return false;memo.add(k);
 for(let u=0;u<=fin[0]-A[0];u++)for(let v=0;v<=fin[1]-A[1];v++)for(let t=0;t<=fin[2]-A[2];t++){if(!u&&!v&&!t&&!d&&!e)continue;let X=d+w(A[1],v)-w(A[0],u),Y=e+w(A[2],t)-w(A[0],u);if(X%3===0&&Y%3===0&&go([A[0]+u,A[1]+v,A[2]+t],2*X/3,2*Y/3,[...path,[u,v,t]]))return true}return false}
 if(go([0,x,x+y],0,0,[])){let s=fin.slice().sort((a,b)=>a-b);surv.push({row,fin,target:[s[1]-s[0],s[2]-s[1]],path:ans})}states+=memo.size}
 return {pairStates,candidates:cand.length,states,surv};
}

const neg=[[2,2],[1,2],[3,1],[2,3],[2,1],[1,3],[3,2]];
const phi=(x,y)=>x===2&&y===2?-3:([[1,2],[3,1],[2,3]].some(([a,b])=>a===x&&b===y)?-2:(neg.some(([a,b])=>a===x&&b===y)?-1:0));
const R=seam(23,neg);
if(R.pairStates!==7347515||R.candidates!==209||R.states!==3872497||R.surv.length!==24)throw Error("target census");
for(let z of R.surv){let [B,x,y]=z.row;if(B<21+phi(...z.target)-phi(x,y))throw Error("potential")}
function firstZero(B=32,K=40) {
 const w=(a,u)=>2**(K-a)-2**(K-a-u),seen=new Set(),Z=new Map();
 function go(a,b,c,d,e,first=false){
  let T=a+b+c,key=[a,b,c,d,e].join();
  if(!first&&d===0&&e===0){let S=[a,b,c].sort((x,y)=>x-y),k=[T,S[1]-S[0],S[2]-S[1]].join();Z.set(k,[a,b,c]);return}
  if(seen.has(key))return;seen.add(key);
  for(let u=0;u<=B-T;u++)for(let v=0;v<=B-T-u;v++)for(let t=0;t<=B-T-u-v;t++){
   if(first&&!(u<v&&v<t))continue;if(!u&&!v&&!t&&!d&&!e)continue;
   let x=d+w(b,v)-w(a,u),y=e+w(c,t)-w(a,u);
   if(x%3===0&&y%3===0)go(a+u,b+v,c+t,2*x/3,2*y/3)
  }
 }
 go(0,0,0,0,0,true);return [seen.size,[...Z.entries()]];
}
const F=firstZero();
if(F[0]!==3764554||F[1].length!==7)throw Error("first");
for(let [key] of F[1]){let [B,x,y]=key.split(",").map(Number);if(B-phi(x,y)<33)throw Error("entry")}
const pref=[[0,4,6],[8,1,0],[1,0,0],[0,0,0],[1,0,0],[1,0,0],[1,0,0],[0,4,0],[0,1,0],[0,0,1],[0,0,1]],seamPath=[[4,0,0],[3,0,0],[1,0,0],[1,3,1],[1,1,0],[0,0,0],[0,1,0],[1,1,1],[0,0,0],[0,1,0],[0,0,0],[0,0,1]];
function witness(m,h){let K=12+7*m+h,P=pref.map(a=>a.slice()),A=[12,10,8];for(let j=0;j<m;j++){let ord=[0,1,2].sort((u,v)=>A[u]-A[v]);for(let a of seamPath){let b=[0,0,0];for(let i=0;i<3;i++)b[ord[i]]=a[i];P.push(b);A=A.map((v,i)=>v+b[i]);}}P.push(A.map(x=>K-x));
let r=P.length,tot=[0,0,0],d=0n,e=0n,Z=0;for(let i=0;i<r;i++){let aa=P[i],w=(a,u)=>(1n<<BigInt(K-a))-(1n<<BigInt(K-a-u)),X=d+w(tot[1],aa[1])-w(tot[0],aa[0]),Y=e+w(tot[2],aa[2])-w(tot[0],aa[0]);if(X%3n||Y%3n)throw Error([m,h,i]);d=2n*X/3n;e=2n*Y/3n;tot=tot.map((v,j)=>v+aa[j]);if(!d&&!e)Z++}if(tot.some(v=>v!==K)||!d||!e||d===e||Z!==m+1)throw Error("counts");
let V=[0,1,2].map(i=>P.map(a=>a[i]+1).reverse()),C=V.map(v=>{let C=0n,p=0;for(let a of v){C=3n*C+(1n<<BigInt(p));p+=a}return C});
let mod=3n**BigInt(r),a=2n**BigInt(r+K),inv=1n;function eg(a,b){if(!b)return [a,1n,0n];let [g,x,y]=eg(b,a%b);return[g,y,x-a/b*y]}inv=(eg(a,mod)[1]%mod+mod)%mod;
let y=(C[0]*inv)%mod+mod*100n;if(!(y&1n))y+=mod;
let starts=C.map(c=>(a*y-c)/mod);for(let i=0;i<3;i++){let x=starts[i];for(let aa of V[i]){let z=3n*x+1n;for(let j=0;j<aa;j++){if(z&1n)throw Error("valuation");z>>=1n}if(!(z&1n))throw Error("odd");x=z}if(x!==y)throw Error("endpoint")}
return {K,r,waits:Z,y:String(y),starts:starts.map(String)}
}
for(let m=0;m<=4;m++)for(let h=0;h<7;h++)console.log(witness(m,h));
```
No universal Collatz termination claim.

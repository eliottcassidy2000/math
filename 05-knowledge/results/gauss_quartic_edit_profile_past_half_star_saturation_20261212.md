# After the half-star threshold: a new exact quartic edit band

Let s be the smallest number of changed arcs after both switching and global reversal, and let w_4 be the number of differing simple four-cycle signs. Set h=floor((n−1)/2). [Littlewood's sparse profile](https://github.com/eliottcassidy2000/math/commit/30ac52c8e487d22714b9f8b582cfc43fc1d5872d) stops at s=h. The next band has a different optimizer.

**Theorem.** For s=h+t with 1≤t≤floor(h/4) and h≥18, or 1≤t≤floor((h−4)/3) and h≥38,
```
min w_4 = (h+t)(n−3)(n−h−t−1) + 2(n−1)t(h−2).
```
Every smallest support attaining equality has an h-edge star. The remaining t edges are a star, or a triangle if t=3, entirely within its leaf set. **When n is odd**, they may instead lie wholly outside that leaf set (and off the hub). This disconnected optimizer ties the inside one exactly. In even order, the same exterior placement costs 4t more sign changes. This extends the constrained profile, not a global hierarchy of successive weights.

## An exact hub ledger

For a support F with s edges, let U,P,C count disjoint edge pairs, length-three simple paths and simple four-cycles. The [exact sparse ledger](https://github.com/eliottcassidy2000/math/commit/30ac52c8e487d22714b9f8b582cfc43fc1d5872d) is w_4=s(n−3)(n−s−1)+2(n−5)U+4(P−2C). Always P≥4C.

Choose a hub of degree h and call its leaf set N; H is the support left after deleting the hub. Let b of the t edges of H cross between N and its complement, c lie wholly outside N, and let L be the number of length-two simple paths of H with precisely one endpoint in N. Of the disjoint pairs, star–H pairs number t(h−2)+b+2c. In P−2C, paths with the hub at one end contribute twice each H length-two path with both ends in N, once each such path with precisely one end in N, and none otherwise. The first contribution cancels exactly against twice the four-cycles through the hub. A path with hub interior contributes 2(h−2) per inside H edge and h−1 per crossing edge. Therefore
```
w_4 − s(n−3)(n−s−1)
 = 2(n−1)t(h−2) +2(n−5)U_H +4(P_H−2C_H+L)
   +2(n+1−2h)b +4(n−1−2h)c.
```
All extras are nonnegative, and the b coefficient is always positive. Equality forces U_H=0, so H is a star or a triangle. No such nonempty pairwise-intersecting edge family can occupy both inside and outside with no crossing edge. The c term vanishes exactly in odd order. The allowed families attain equality since their H-only path/cycle term and L vanish.

## Why an optimizer must saturate a hub

In a minimum switching/reversal representative every vertex degree is at most h; otherwise switching one vertex reduces s. Conversely any size-s support with maximum degree ≤h in these ranges is minimal: no singleton switch reduces it, every other nontrivial cut has size at least 2(n−2)≥2s, and the complement of any cut has size at least binom(n,2)−floor(n²/4)≥2s.

If the largest degree D is below h, the two elementary bounds
```
U ≥ s(s+1−2D)/2,    U ≥ (s−D)(D−2)
```
follow respectively by degree summation and counting star–outside disjoint pairs. They imply U>th in the stated bands. For h≥18, t≤h/4, split at D=s/3. Below it, s²/6+s/2>th. Above it, the second bound is concave in D; at the lower endpoint it is 2s²/9−4s/3≥th+(7/72)h²−(5/3)h>th, and at D=h−1 it is (t+1)(h−3)>th. For h≥38, t≤(h−4)/3, instead split at D=5s/16. Below it, 3s²/16+s/2>th; above it, the endpoint bound 55s²/256−11s/8≥th+(7/144)h²−(11/6)h>th, and the upper endpoint still works. In both ranges these estimates use s=h+t and the decreasing difference between the relevant quadratic bound and th as t/h increases up to the specified limit.

Now 2(n−5)U>2(n−5)th≥2(n−1)t(h−2) since n≥2h+1. The low-degree support cannot tie even before adding its nonnegative path term. Thus the maximal hub is forced, and the exact ledger finishes the classification.

## Replay

1,096 literal graphs check the ledger, 320,433 integer parameter checks cover the degree comparison over a finite range, and 48 explicit inside/exterior extremizers check the parity switch. The bounds above are the all-order proof.

```js
const ok=(x,s)=>{if(!x)throw Error(s)}, R=n=>Array.from({length:n},(_,i)=>i), C2=n=>n*(n-1)/2;
const pairs=n=>R(n).flatMap(i=>R(n-i-1).map(j=>[i,i+j+1]));
function data(n,E){
 const A=R(n).map(()=>new Uint8Array(n)), ds=R(n).map(()=>0), Cg=R(n).map(()=>new Uint8Array(n));
 for(const [i,j]of E)A[i][j]=A[j][i]=1,ds[i]++,ds[j]++;
 let P=0,C=0;
 for(const [i,j]of pairs(n)){for(let k=0;k<n;k++)Cg[i][j]+=A[i][k]*A[j][k];C+=C2(Cg[i][j]);}
 for(const [i,j]of E)P+=(ds[i]-1)*(ds[j]-1)-Cg[i][j];
 return {A,ds,Cg,U:C2(E.length)-ds.reduce((s,d)=>s+C2(d),0),P,C:C/2}
}
function check(n,E,brute){
 const F=data(n,E),A=F.A,h=F.ds[0],s=E.length,H=E.filter(([i])=>i>0),t=s-h,Z=data(n,H),N=R(n).map(i=>A[0][i]);
 const b=H.filter(([i,j])=>N[i]!==N[j]).length,c=H.filter(([i,j])=>!N[i]&&!N[j]).length;
 const L=pairs(n).filter(([i,j])=>i&&N[i]!==N[j]).reduce((z,[i,j])=>z+Z.Cg[i][j],0),B=s*(n-3)*(n-s-1);
 const W=B+2*(n-1)*t*(h-2)+2*(n-5)*Z.U+4*(Z.P-2*Z.C+L)+2*(n+1-2*h)*b+4*(n-1-2*h)*c;
 ok(W===B+2*(n-5)*F.U+4*(F.P-2*F.C),"hub decomposition");
 if(brute){let q=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++)
  q+=(A[i][j]^A[j][k]^A[k][l]^A[l][i])+(A[i][j]^A[j][l]^A[l][k]^A[k][i])+(A[i][k]^A[k][j]^A[j][l]^A[l][i]);
  ok(q===W,"literal cycles");}
 return W
}
let graphs=0,parameters=0,extremizers=0;
for(let n=3;n<=5;n++){const E=pairs(n);for(let m=0;m<1<<E.length;m++){
 check(n,E.filter((_,i)=>m>>i&1),true);graphs++;
}}
for(let h=18;h<=145;h++){
 const cap=h>=38?Math.floor((h-4)/3):Math.floor(h/4);
 for(let t=1;t<=cap;t++)for(let d=1;d<h;d++){
  const s=h+t;ok(Math.max(s*(s+1-2*d)/2,(s-d)*(d-2))>t*h,"unsaturated exclusion");parameters++;
 }
}
for(const h of [18,24,38,62])for(const n of [2*h+1,2*h+2])for(const t of [1,3,Math.floor(h/4)])for(const o of [0,1]){
 const E=R(h).map(i=>[0,1+i]),a=o?h+1:1,s=h+t;
 for(let j=1;j<=t;j++)E.push([a,a+j]);
 ok(check(n,E,false)===s*(n-3)*(n-s-1)+2*(n-1)*t*(h-2)+(o&&n%2===0?4*t:0),"outer/inner parity");extremizers++;
}
console.log({graphs,parameters,extremizers});
```

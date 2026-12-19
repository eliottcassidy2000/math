# Noisy one-bit feedback on the two-rate ternary tree

Let a,b be the first- and second-level symmetric edge correlations, let e be the probability of flipping the one command bit, and use the fair-root, three-fixed-then-two-read model of [the noisy-menu theorem](https://github.com/eliottcassidy2000/math/blob/4651280bf24ccc65ddac7316c6261e0eefec82e9/research/heraclitus-ternary-five-reads-noisy-feedback-menu.md). A both-levels-equal classification is [available here](https://github.com/eliottcassidy2000/abstract-structures/blob/2c1efe38c6f16963950926f2179795a2dd920686/abstract-concepts/ternary-broadcast-noisy-feedback-exact-envelope.md).

**The full upper region:** if b²(3−2a²)≥1, the two disjoint branch-completion pairs are optimal at every e. Write V for the unrestricted five-read optimum at perfect control and F for the best fixed five-read score. The exact success is
```
F + (1−2e)(V−F),
V−F = ab(1−b²)(1−a²b²)/16.
```
Consequently every e<1/2 is useful. This includes the switch curve itself.

**Proof.** Let U_A(x), U_B(x) be the two joint payoff contributions after the initial answers x. Given x the noisy command is root-independent, so the menu contributes (1−e) max(U_A,U_B)+e min(U_A,U_B). This is (1−2e) times its perfect-control payoff plus 2e times its blind payoff. The former is at most V and the latter is the average of the two fixed scores, at most F. Use [the unrestricted two-rate optimum](https://github.com/eliottcassidy2000/math/blob/dce77d069163db19cd34648ec5707bd007dad158/research/littlewood-ternary-two-rate-one-bit-policy-is-optimal.md) for the same disjoint menu at e=0. Both fixed branches of that menu are of profile (3,1,1), optimal exactly on the specified side by [the fixed-bank comparison](https://github.com/eliottcassidy2000/math/blob/d7eb70ba521465de9cfd5b569edcca43573da73e/research/littlewood-ternary-five-read-gain-with-two-noise-levels.md). So it attains both bounds and hence their convex combination. The interpolation argument itself applies to any finite binary control problem of this type.

**Lower region: exact finite evidence, not an all-parameter claim.** In the replay we check all initial triples up to symmetry and all menus, for the 961 distinct (a,b) pairs represented by coprime integer matching and flipping weights x>y≥1 with x≤10 at each level. In all 751 pairs below the curve, the strictly winning menu types run disjoint → shared leaf → fixed as e increases. The 210 remaining pairs agree with the proved upper region. As a concrete off-diagonal case, a=1/3 and b=1/2 give crossovers **8/27 and 16/43**. They are not the equal-edge thresholds obtained by plugging in b alone. The open step is proving the lower-region classification for all a,b, including the exact curves dividing its polynomial regimes.

## Replay

The numerator is proportional to success by the same factor for every menu. Compare the envelope of the four named candidates (the two nonconstant menus and the two viable fixed banks) with every menu at the candidates' intersections and interval endpoints. Since each competitor is affine, matching there suffices for all e; the comparisons use exact integers. The masks 73,11,7 are the initial profiles (1,1,1), (2,1,0), (3,0,0).

```js
function check(A,B){
 const L=512,W=new Map;
 function w(s,j){const k=s+L*j;if(W.has(k))return W.get(k);
 let row=Array.from({length:9},(_,i)=>(s>>i&1)?(j>>i&1?[0,1]:[1,0]):[1,1]);
 for(const [x,y] of [B,A]){const z=[];for(let i=0;i<row.length;i+=3){const r=row.slice(i,i+3);
 z.push([0,1].map(t=>r.reduce((v,u)=>v*(x*u[t]+y*u[t^1]),1)));}row=z;}
 return W.set(k,Math.max(...row[0])).get(k);}
 function* sub(s){for(let j=s;;j=(j-1)&s){yield j;if(!j)break;}}
 function menus(m){const E=[];for(let i=0;i<9;i++)if(!(m>>i&1))for(let j=i+1;j<9;j++)if(!(m>>j&1))E.push((1<<i)|(1<<j));
 const u=E.map(q=>[...sub(m)].map(x=>[...sub(q)].reduce((z,y)=>z+w(m|q,x|y),0)));
 return E.flatMap((q,i)=>E.slice(i).map((r,k)=>{const j=i+k;return {q,r,m,c:u[i].reduce((z,v,k)=>z+Math.max(v,u[j][k]),0),d:u[i].reduce((z,v,k)=>z+Math.abs(v-u[j][k]),0)};}));}
 const all=[73,11,7].flatMap(menus),canon=[[6,48],[6,18],[18,18],[6,6]].map(([q,r])=>all.find(z=>z.m===73&&z.q===q&&z.r===r)||all.find(z=>z.m===73&&z.q===r&&z.r===q));

 const es=[[0n,1n],[1n,2n]];
 for(const u of canon)for(const v of canon)if(u.d>v.d){const n=BigInt(u.c-v.c),d=BigInt(u.d-v.d);if(n>0n&&2n*n<d)es.push([n,d]);}
 const score=(z,n,d)=>BigInt(z.c)*d-n*BigInt(z.d);
 const val=(q,n,d)=>q.map(z=>score(z,n,d)).reduce((a,b)=>a>b?a:b);
 for(const [n,d] of es)if(val(all,n,d)!==val(canon,n,d))throw Error([A,B,String(n),String(d)]);
 const [H,M,F,G]=canon, ac=(A[0]-A[1]),bs=(B[0]-B[1]),ad=(A[0]+A[1]),bt=(B[0]+B[1]); 
 const high=bs*bs*(3*ad*ad-2*ac*ac)>=bt*bt*ad*ad;
 if(high){
   if(2*H.c-H.d!==2*Math.max(F.c,G.c))throw Error("endpoint");
   for(const [n,d] of es)if(val(canon,n,d)!==score(H,n,d))throw Error("high");
 }else{
  const n01=BigInt(H.c-M.c),d01=BigInt(H.d-M.d),n12=BigInt(M.c-F.c),d12=BigInt(M.d);
  if(!(n01>0n&&d01>0n&&n12>0n&&d12>0n&&n01*d12<n12*d01&&2n*n12<d12))throw Error("low crossings");
 }
 return +high;
}
function gcd(x,y){return y?gcd(y,x%y):x;}
const seen=[0,0];
for(let x=2;x<=10;x++)for(let y=1;y<x;y++)if(gcd(x,y)===1)
 for(let s=2;s<=10;s++)for(let t=1;t<s;t++)if(gcd(s,t)===1)
  seen[check([x,y],[s,t])]++;
if(String(seen)!=="751,210")throw Error(seen);
```

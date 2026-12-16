# A permanent two-block hole and a tenfold full-ending exclusion

**PROVED / FINITE-EXACT.** In the [full-ending two-local-hit model](https://github.com/eliottcassidy2000/math/blob/5b2823bfabcb1347b499690c28913f836640045d/research/gilbreath-full-ending-exact-mod9-divisor-and-width4096-exclusion.md), put b=2k and let P be the primorial through b+1. The alternating first block uses gaps C+K,C, then there are b copies of mP and b copies of nP. Require both seams to first exceed their own initial gap at depth b; in particular n>2m. The actual full-ending cap exceeds **500,000P** at widths **4096, 32768, 65536**. No attained cap or prime occurrence is claimed.

| Width | Last two blocks jointly clear the first 28 nearby wheels (pairs with n<=500,000) | Integer scales left by small wheels and first hits | Survive reinserting alternating first block |
|---:|---:|---:|---:|
| 4096 | 9,306 | 71,315 | 0 |
| 32768 | 720 | 49,858 | 0 |
| 65536 | 225 | 42,936 | 0 |

All remaining scales are vetoed by at most the first twelve nearby wheels. The longer 28-wheel preliminary pair screen is only a necessity filter; removing the other prime wheels cannot invalidate these exclusions. The sieve never builds an inverse table for every relevant prime.

## The two-full-block shadow has a permanent hole

For **every even b>=4**, take (m,n)=(1,b/2+1). Modulo any p<=b+1 the physical gaps mP,nP vanish, so the two full blocks alone pass. Modulo any p>b+1, divide by P and use the seam as origin. The signed offset **−(b+2)** is absent on both sides. On the left, a collision would require p dividing b+2−j for 0<=j<=b, which is a positive integer below p (b+2 is even). On the right, that offset is −2n, so a collision requires p dividing (j+2)n with neither factor zero modulo p. This one integer hole works on every large wheel. It is a statement about the two-full-block projection, not the full three-block word or one common integer origin.

The pair screen also proves that this is the unique cheapest projected pair at the three widths in the table. Thus checking more wheels on the two-full-block shadow alone cannot establish our larger exclusions. Inserting the translated alternating pair of lanes, rather than stricter independent tests on the long blocks, is what closes the remaining candidates. Compare the [residue precision atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision) on side information lost by projection.

## Exhaustion and an integer-only scale filter

At p>b+1 let h=p−b−1. With both gaps units, the pair-hole condition is mx+ny=0 mod p for some 1<=x,y<=h. If either gap vanishes, the pair always has a hole since the moving block visits b+1<p addresses including the stationary seam. Store the eligible ratios m/n once per prime. At the first prime p, enumerate m by residue classes modulo p for each n; reject against the next 27 tables. This enumerates every pair below the cap without naively scanning the full triangular range.

For the third letter write 5+3v. Then K=D(n−m)B/v with D the exact [small-wheel divisor](https://github.com/eliottcassidy2000/math/blob/5b2823bfabcb1347b499690c28913f836640045d/research/gilbreath-full-ending-exact-mod9-divisor-and-width4096-exclusion.md) and B=P/(3D). Positivity, the two hits, and mod 3 force 5(n−m)<3mv<8(n−m) and equal 3-adic valuations for v and n−m. The remaining integrality condition is v/gcd(v,B) divides n−m. Here B is squarefree, so a sieve computes gcd(v,B) by multiplying each relevant prime once on its multiples. No big-integer division is needed in that inner loop. Reinsert both alternating lanes with the same translated address and veto exactly when every candidate common hole is lost. The cross-check at width 128 identifies (m,n,5+3v)=(36,393,68), agreeing with the earlier optimum. The bound table is finite and concerns wheel admissibility, not consecutive primes or a proof of Gilbreath.

```js
const pr=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
function rows(b,j=12){
 const out=[];for(let p=b+2;out.length<j;p++)if(pr(p)){
  const h=p-b-1,mod=x=>(x%p+p)%p,inv=new Int32Array(p);inv[1]=1;
  for(let i=2;i<p;i++)inv[i]=mod(-Math.floor(p/i)*inv[p%i]);
  const R=new Uint8Array(p);
  for(let x=1;x<=h;x++)for(let y=1;y<=h;y++)R[mod(-y*inv[x])]=1;
  const r=[];for(let i=1;i<p;i++)if(R[i])r.push(i);
  out.push({p,h,R,r,inv});
 }return out;
}
function pairScan(b,cap,J=12){
 const [q,...ps]=rows(b,J);const {p,r}=q;let pair=0,first=null, layers=new Array(J).fill(0), checks=0, left=[];
 for(let n=3;n<=cap;n++){
  const a=n%p;
  function scan(m){for(;2*m<n;m+=p){
     checks++;layers[0]++;
     let good=true;
     for(let i=0;i<ps.length;i++){
      const row=ps[i],x=m%row.p,y=n%row.p;
      if(x&&y&&!row.R[x*row.inv[y]%row.p]){good=false;break;}
      layers[i+1]++;
     }
     if(good){if(first===null)first=[m,n];pair++;left.push([m,n]);}
  }}
  if(!a){for(let m=1;2*m<n;m++){scan(m);if(m===p)break;}continue;}
  scan(p);
  for(let z of r){scan(z*a%p);}
 }
 return {b,cap,pair,first,layers,left};
}const mod=(x,p)=>(x%p+p)%p;
function afterPair(b,cap,J){
 const {left: pairs,layers}=pairScan(b,cap,J);
 const k=b/2,force=(p)=>{if(p===2)return true;if(p===3)return false;
   if(p<=k+1)return true;
   const l={1:5,2:7,4:8,5:1,7:2,8:4}[p%9],r=(l*p+4)/9;
   return p-k<=r&&r<=k+1;
 };
 let P=1n,D=1n,bank=[];
 for(let p=2;p<=b+1;p++)if(pr(p)){P*=BigInt(p);if(force(p))D*=BigInt(p);else if(p!==3)bank.push(p);}
 const B=P/(3n*D), maxV=Math.max(1,...pairs.map(([m,n])=>Math.ceil(8*(n-m)/(3*m))));
 let goodDiv=new Int32Array(maxV+1);goodDiv.fill(1);
 for(const p of bank)for(let v=p;v<=maxV;v+=p)goodDiv[v]*=p;
 const factor3=n=>{let r=0;while(n%3===0){n/=3;r++;}return r;};
 const wheels=rows(b,J).map(o=>({...o,q:BigInt(o.p),Jinv:o.inv[Number(P%BigInt(o.p))]}));
 let tried=0,left=[],hit=new Array(J).fill(0);
 const legal=(m,n,v)=>{
  let T=null;
  for(let i=0;i<wheels.length;i++){
   const {p,q,inv,h,Jinv}=wheels[i], f=m%p,g=n%p;
   if(!f&&!g)continue;
   let K;
   if(v%p)K=mod((n-m)*inv[(3*v)%p],p);
   else {if(T===null)T=D*(BigInt(n-m)*B/BigInt(v));K=mod(Number(T%q)*Jinv,p);}
   const A=mod(2*f-9*K,p), X=mod(f-4*K,p),Z=mod(k*A+b*f,p),ia=inv[A];
   const ok=z=>{
    let even=mod(z+Z,p),odd=mod(even-X,p);
    if(A)return mod(even*ia,p)>k&&mod(odd*ia,p)>=k;
    return even!==0&&odd!==0;
   };
   let yes=false;
   if(f){for(let x=1;x<=h;x++){let z=(x*f)%p;if(g&&mod(-z*inv[g],p)>h)continue;if(ok(z)){yes=true;break;}}}
   else for(let y=1;y<=h;y++){let z=mod(-y*g,p);if(ok(z)){yes=true;break;}}
   if(!yes){hit[i]++;return false;}
  }
  return true;
 };
 for(const [m,n] of pairs){
  const d=n-m,t=factor3(d);
  for(let v=Math.floor(5*d/(3*m))+1;3*m*v<8*d;v++){
   if(d%(v/goodDiv[v])||factor3(v)!==t)continue;
   tried++;
   if(legal(m,n,v))left.push([m,n,v]);
  }
 }
 return {b,cap,J,numPairs:pairs.length,tried,hit,left:left.slice(0,30),survive:left.length,maxV};
}

for(const [b,pairs,tried] of [[4096,9306,71315],[32768,720,49858],[65536,225,42936]]){
 const r=afterPair(b,500000,28);
 if(r.numPairs!==pairs||r.tried!==tried||r.survive||r.hit.slice(12).some(Boolean))throw Error(JSON.stringify(r));
 const s=pairScan(b,b/2+1,28);
 if(JSON.stringify(s.left)!==JSON.stringify([[1,b/2+1]]))throw Error("projected optimum");
}
const c=afterPair(128,393,90);
if(JSON.stringify(c.left)!=="[[36,393,21]]")throw Error("small cross-check");
```

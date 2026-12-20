# The six-name ledger numerator has fourteen negative roots

The six-name full permutation-swap ledger polytope has dimension 14, exactly 155,520 ordered-tree vertices, and `130725862085625441872739423345` lattice ledgers in dilation one. Its normalized volume is **9858554666762326060815785555217011670046**. The full Ehrhart numerator, in ascending powers, is:
```
1,
130725862085625441872739423330,
1990585962628059958784355960300300,
537907813820598040583311491547306705,
23174485797297028233060107385725807925,
297110427306946931000756058906365621367,
1470285850965254999325689420363690243505,
3175714346827795815993097147722085447110,
3150314770160341845862480263624972134640,
1434561766363697643152732430162062742480,
284641819918655300792882103312728753628,
21720256445901079668137597697923657730,
489323836426724530154600103546856460,
1720511867554770891400909026390270,
97632049299736887308636984595
```
Exact rational evaluations at the 15 ordered points below alternate in sign, beginning and ending positive. This certifies 14 distinct negative real roots:
```
-1000000, -1000, -100, -20, -6, -3, -13/10, -4/5, -7/20, -3/20, -7/100, -3/200, -1/1000, -1/25000, 0
```

## A faster exact cone coefficient
Use the [five-name Brion method](https://github.com/eliottcassidy2000/math/blob/a34aa0aea27a4579ae68d89275dea7abe82b86b4/research/shannon-permutation-swap-five-name-ehrhart-brion.md) with the [ordered-tree tangent basis](https://github.com/eliottcassidy2000/math/blob/0c345fa53565f047a9088401b5c879a6be1e931a/research/nemenyi-permutation-fence-face-lattice-and-delzant-basis.md). There is no need to multiply D truncated Todd factors individually at every vertex. Let Q(z)=∏_i [d_i z/(exp(d_i z)−1)], where d_i are the signed projections of the tangent rays. Its exponential-series logarithm has coefficients
```
ell_1 = −sum(d_i)/2,
ell_j = −(B_j/j) sum(d_i^j)   for j≥2,
```
where the odd Bernoulli numbers after B_1 vanish. This follows by differentiating log(z/(exp(z)−1)) and integrating with constant zero. If Q(z)=Σ P_j z^j/j!, the identity Q'=Q(log Q)' gives P_0=1 and
```
P_j = Σ_(k=1)^j binom(j−1,k−1) ell_k P_(j−k).
```
Work at integer scale S=720720, replacing ell_j by S^j ell_j, then rescale after convolution. For six names the direct product of truncated series at projection (0,1,…,14) and this recurrence at the different projection (2i mod 15)−4 produce identical coefficients; the recurrence also independently reproduces the [four-name interval count](https://github.com/eliottcassidy2000/math/blob/56b5eca46f2b38251295e79b00485d318ffc8353/research/erdos-gilbreath-swap-polytope-ehrhart-volume.md).

```js
function calc(n,wOffset=0) {
const E=[]; for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const D=E.length-1,fac=[1n];for(let j=1;j<=Math.max(n,D+1);j++)fac[j]=fac.at(-1)*BigInt(j);
const bin=(n,k)=>fac[n]/fac[k]/fac[n-k];
const W=E.map((_,i)=>BigInt(wOffset?((i*2)%E.length)-4:i));
const S=720720n; const B=[S,-S/2n,S/6n,0n,-S/30n,0n,S/42n,0n,-S/30n,0n,5n*S/66n,0n,-691n*S/2730n,0n,7n*S/6n];
const denDir=fac[D]**BigInt(D), den=denDir*fac[D]*S**BigInt(D);
let verts=0, num=Array(D+1).fill(0n), cache=new Map;const binTab=Array.from({length:D+1},(_,j)=>Array.from({length:j+1},(_,i)=>bin(j,i)));
const r=lab=>fac[n]/[...new Set(lab)].reduce((p,k)=>p*fac[lab.filter(x=>x===k).length],1n);
for(let a=-D;a<=D;a++)if(a){const J=[0n,-S*BigInt(a)/2n];for(let j=2;j<=D;j++)J[j]=-(B[j]*(S*BigInt(a))**BigInt(j))/(S*BigInt(j));cache.set(a,J);}
function visit(lab,T,owners,val){
 if(T.length===n-1){verts++;
  const d=[];
  for(let i=1;i<T.length;i++)d.push(W[T[i]]-W[T[i-1]]);
  for(let j=0;j<E.length;j++)if(!T.includes(j))d.push(W[j]-W[owners[j]]);
  let div=1n, ell=Array(D+1).fill(0n);
 for(const a of d){div*=a;const J=cache.get(Number(a));for(let j=1;j<=D;j++)ell[j]+=J[j];}
 let P=[1n,...Array(D).fill(0n)];
 for(let j=1;j<=D;j++)for(let k=1;k<=j;k++)if(ell[k])P[j]+=binTab[j-1][k-1]*ell[k]*P[j-k];
 P=P.map((x,j)=>x*S**BigInt(D-j));
 if(denDir%div)throw "denDir";
  for(let k=0;k<=D;k++)num[k]+=((-1n)**BigInt(D))*(denDir/div)*bin(D,k)*(val**BigInt(k))*P[D-k];
  return;
 }
 const rr=r(lab);
 for(let j=0;j<E.length;j++){
  const [u,v]=E[j], a=lab[u], b=lab[v];if(a===b)continue;
  const next=lab.map(x=>x===b?a:x), o=owners.slice();
  for(let i=0;i<E.length;i++){const [x,y]=E[i];if(o[i]<0&&next[x]===next[y])o[i]=j;}
  visit(next,[...T,j],o,val+(rr-r(next))*W[j]);
 }
}
visit(Array.from({length:n},(_,i)=>i),[],Array(E.length).fill(-1),0n);
const at=t=>{const y=num.reduce((s,x,k)=>s+x*BigInt(t)**BigInt(k),0n);if(y%den)throw "not integral";return y/den;};
const er=Array.from({length:D+1},(_,i)=>at(i));
const h=er.map((_,i)=>er.slice(0,i+1).reduce((s,x,j)=>s+x*((-1n)**BigInt(i-j))*bin(D+1,i-j),0n));
if(num[D]*fac[D]%den)throw "non-integer volume";
const volume=num[D]*fac[D]/den;
if(h.reduce((s,x)=>s+x,0n)!==volume)throw "volume";
return {verts,E:er.map(String),h:h.map(String),volume:String(volume)};
}
const result=calc(6,1);
console.log(result);
const h=result.h.map(BigInt);
const pts=[[-1000000,1],[-1000,1],[-100,1],[-20,1],[-6,1],[-3,1],[-13,10],[-4,5],[-7,20],[-3,20],[-7,100],[-3,200],[-1,1000],[-1,25000],[0,1]];
if(pts.some(([p,q],i)=>(h.reduce((s,b,j)=>s+b*BigInt(p)**BigInt(j)*BigInt(q)**BigInt(14-j),0n)>0n)!==(i%2===0)))throw Error("root signs");
```

The supplied Bernoulli list is sufficient through dimension 14. This verifies real-rootedness at six names only; it is not a proof in all sizes. These are counts for the abstract ledger polytope, not actual prime runs.

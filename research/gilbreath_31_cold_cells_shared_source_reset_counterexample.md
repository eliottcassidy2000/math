# A 31-cell cold stretch does not reset a shared hot source

The input is the **consecutive actual primes** from 841081 through 842047. Use full gaps and depth zero for the raw gap row. Change the single **synthetic** source gap between 841459 and 841541 from 82 to 86, holding all the other gap inputs fixed. This second tape is not asserted to come from primes.

At depth 32 the reference row is
```
40,2,4,2,2,0,0,0,4,0,0,2,4,2,0,0,0,2,4,2,0,2,2,0,2,2,0,0,4,0,0,2,36
```
The change replaces just its two endpoints 40,36 by 44,40. Both endpoints depend on the **same** raw source; their cones meet only there. The 31 cold values are exactly identical, both endpoint heat flags agree, and the signed difference of hot ends is four in both cases. The **entire mod-four chart** also agrees: for even parents, negation does not change their difference modulo four. Nevertheless the depth-64 apex rises from 4 to 8. Thus neither the full cold word nor a contrast/parity read is enough to reset on this envelope. This does not contradict a common-suffix reset theorem for a single scalar input and mandated drivers; here the two ends share an uncertain input, and the cold word is not a single common driver sequence for their future apex.

## What to carry instead

On this fixed tape allow the marked raw gap H to be any even integer at least 52. The same interior stays fixed, and the ends are exactly H−42,H−46. The apex is 0 for 52≤H≤80, 4 for H=82,84, and 8 for H≥86. Therefore once that collar and its common source are known, a single threshold read **H≤84** is sufficient for the downstream cap-four question on the entire unbounded family. It is necessary to distinguish the two sides; no need to recover H. This is an integral one-parameter transport certificate, not a bound asserting which H occur on different actual prime tapes.

## Replay with exact integer piecewise-affine folds

Use parameter h=H/2. Each piece stores inclusive integer endpoints (the final right endpoint can be infinity), slope, and intercept in half-gap units. Intersect parent pieces and split at the exact sign cut of their affine difference. No grid cutoff or rounding of the value is used.
```js
const P=[];
for(let n=841081;n<=842047;n+=2){let p=3;while(p*p<=n&&n%p)p+=2;if(p*p>n)P.push(n)}
if(P.length!==66||P[32]!==841459||P[33]!==841541)throw Error("prime tape");
const A=P.slice(1).map((p,i)=>p-P[i]);
const calc=(A=>{
const abs=(u,v)=>{const w=[];let i=0,j=0;function put(l,r,m,b){if(l>r)return;const z=w.at(-1);if(z&&z[1]+1===l&&z[2]===m&&z[3]===b)z[1]=r;else w.push([l,r,m,b])}
while(i<u.length&&j<v.length){const x=u[i],y=v[j],l=Math.max(x[0],y[0]),r=Math.min(x[1],y[1]),m=x[2]-y[2],b=x[3]-y[3];
 if(m===0)put(l,r,0,Math.abs(b));else if(m>0){const k=Math.ceil(-b/m);put(l,Math.min(r,k-1),-m,-b);put(Math.max(l,k),r,m,b)}else{const k=Math.floor(-b/m);put(l,Math.min(r,k),m,b);put(Math.max(l,k+1),r,-m,-b)}
 if(x[1]<=y[1])i++;if(y[1]<=x[1])j++}
return w};
let R=A.map((h,i)=>[[1,Infinity,+(i===32),i===32?0:h/2]]),saved;
for(let k=1;R.length>1;k++){R=R.slice(1).map((x,i)=>abs(x,R[i]));if(k===32)saved=R}
return {endpoints:[saved[0],saved.at(-1)],interior:saved.slice(1,-1),apex:R[0]};
});
const R=calc(A),v=(a,h)=>{const p=a.find(([l,r])=>l<=h&&h<=r);return p[2]*h+p[3]};
const expect=[1,2,1,1,0,0,0,2,0,0,1,2,1,0,0,0,1,2,1,0,1,1,0,1,1,0,0,2,0,0,1];
function same(parts,l,r,m,b){
 for(const [L,R,M,B] of parts){const a=Math.max(L,l),z=Math.min(R,r);if(a>z)continue;
   if(M*a+B!==m*a+b|| (a<z&&M!==m))throw Error("affine restriction")}
}
same(R.endpoints[0],26,Infinity,1,-21);
same(R.endpoints[1],26,Infinity,1,-23);
R.interior.forEach((p,i)=>same(p,26,Infinity,0,expect[i]));
same(R.apex,26,40,0,0);same(R.apex,41,42,0,2);same(R.apex,43,Infinity,0,4);
console.log({ref:2*v(R.apex,41),perturbed:2*v(R.apex,43)});
```

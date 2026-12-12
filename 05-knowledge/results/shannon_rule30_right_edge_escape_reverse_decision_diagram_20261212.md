# Right-edge Rule 30 escape certificates through lag 60

2026-12-12. Extends [Nemenyi's finite-strip Poisson bound](https://github.com/eliottcassidy2000/math/commit/471e9079931a408582606b72166f28b4d057182b) from every even lag through 24 to every even lag through 60. No claim about the fixed single-seed central column or about escape at every width.

The exact maximal ranks at d=2,4,...,60 are

    2,4,5,7,7,8,10,12,12,13,14,15,16,17,18,20,20,21,22,23,24,25,27,28,29,30,31,32,33,34.

Thus the fair-input right-edge certificate count W in any M-point set, with lambda=M 2^(-t), satisfies the same local-dependence estimate with the new constants:

    dTV(W,Poisson(lambda)) <= min(1,lambda) [
        (12t-10) 2^(-t) + 120 (1-2^(-34))^floor((t-1)/34) + 2^(-28)].

The final constant 2^(-28) comes from 4 sum_{h>=31} 2^(-h), charging the unverified even lags by distinct pivots. The finite check improves the limiting allowance, not the dense unthinned limit. The escape probability used here is a worst-case lower bound, so this is not an accurate finite-t rate.

## Exact recurrence and reverse scan

Index the n=d-1 state bits x_0,...,x_(n-1) from the drive. For i>=1 the next bit is y_i=x_(i-2) xor (x_(i-1) or x_i), with x_(-1)=0; y_0 is the arbitrary new drive bit. Before taking the next state, safety requires x_(n-2)=x_(n-1), also with x_(-1)=0 when n=1.

Let C_t be the states from which *every* length-t choice of drives is safe. Start C_0 as the full cube. Then C_(t+1) tests current safety and requires both successor choices in C_t. C_t empty and C_(t-1) nonempty means the maximum shortest escape rank is t. Direct enumeration scans 2^59 states at d=60.

Store C_t instead as a reduced ordered binary decision diagram, variable order from the target back to the drive. During reverse scanning the initial two high bits test safety. After taking x_i, the already read x_(i+1),x_(i+2) determine y_(i+2), so descend the old diagram immediately. At the end, read y_1=x_0 or x_1, then test both y_0 choices. Thus a memo key consists only of the input index, last two higher bits, and one old diagram node. Nodes with identical low and high children reduce to the child; identical triples merge. Every original state is still tested implicitly. At d=60 the largest created layer had 1,398,443 nodes including terminals, and the first empty layer was exactly 34.

The forward-order implementation separately verified all even widths through 46. The two directions matched all overlapping checks made. The reverse algorithm below takes seconds to tens of seconds depending on width; the optional limits throw an error rather than assert coverage.

```js
function reverse(d,cap=4*d,lim=1200000){
 const n=d-1;let b=[[-1,0,0],[-1,1,1]],root=1,maxNodes=0,sizes=[];
 const step=(B,id,i,z)=>B[id][0]===i?B[id][z+1]:id;
 for(let t=1;t<=cap;t++){
  let next=[[-1,0,0],[-1,1,1]],unique=new Map,cache=new Map;
  function add(i,l,h){if(l===h)return l;let k=i+':'+l+':'+h;let j=unique.get(k);if(j===undefined){j=next.length;unique.set(k,j);next.push([i,l,h])}return j}
  function rec(i,last,node){
   if(!node)return 0;
   if(i<0){const z=step(b,node,1,+(last!==0));return step(b,z,0,0)&&step(b,z,0,1)?1:0}
   const key=(node*d+i)*4+last,c=cache.get(key);if(c!==undefined)return c;
   let out=[];
   for(let x=0;x<2;x++){
    if(i===n-2&&x!==(last&1)){out.push(0);continue}
    const y=x^(+(last!==0));out.push(rec(i-1,((last<<1)|x)&3,i<=n-3?step(b,node,i+2,y):node));
   }
   const q=add(i,out[0],out[1]);cache.set(key,q);if(cache.size>lim)throw Error('cap at step '+t);return q;
  }
  let nr;
  try{
   // For d=2 there is only x_0; target equality uses x_{-1}=0.
   nr=n===1?add(0,(step(b,root,0,0)&&step(b,root,0,1))?1:0,0):rec(n-1,0,root);
  }catch(e){return {d,error:''+e,maxNodes,sizes}}
  maxNodes=Math.max(maxNodes,next.length);sizes.push(next.length);
  if(!nr)return {d,rank:t,maxNodes,sizes};b=next;root=nr;
 }
 return {d,maxNodes,sizes,error:'depth cap'}
}
const expected=[2,4,5,7,7,8,10,12,12,13,14,15,16,17,18,20,20,21,22,23,24,25,27,28,29,30,31,32,33,34];
// Run a range via node replay.js FIRST LAST; defaults to just width 60.
const first=+(process.argv[2]||60), last=+(process.argv[3]||first);
for(let d=first;d<=last;d+=2){
 const a=reverse(d,d,4000000);
 if(a.error||a.rank!==expected[d/2-1])throw Error(JSON.stringify(a));
 console.log(d,a.rank,a.maxNodes);
}
```

Archive sparks: [exact residuals in the tournament concordance decision](https://github.com/eliottcassidy2000/math/commit/9765e052b15809773dc9207ff4ec48691703d8f7) suggested keeping an exact rather than sampled verdict; [the finite-covering audit](https://github.com/eliottcassidy2000/math/commit/011919be0209b7f988af335c401e7014a647fccc) suggested separating a finite escape result from an all-width route; [hypercube Walsh levels](https://github.com/eliottcassidy2000/math/commit/44fed6e3d5c91c12dabdf1ea8c63522b3e748581) suggested scanning in the observation-friendly direction rather than enumerating bit tapes.

# Exact odd rook spectrum: 3×3 through 3×15, and five thicker geometries

For individual rook XOR queries with two wrong replies, up to global complement, each board in the table has worst-case cost exactly ceil(3mn/2)+2. The [odd rollback lower bound](https://github.com/eliottcassidy2000/math/commit/568e210c4bbb31c09fb1e572e6153eb9c3622156) is universal. These exact upper bounds extend the [5×5 certificate](https://github.com/eliottcassidy2000/math/commit/efdf16f5a333b205c4c9dba1d601c3b675d53e7a), not a proof for all odd rectangles.

| m×n | optimum | omitted edges (zero-based row-major cells) | small shores | first-pass cases |
|---|---:|---|---:|---:|
| 3×3 | 16 | (6,7),(7,8) | 54 | 79 |
| 3×5 | 25 | (1,11),(5,7) | 71 | 232 |
| 3×7 | 34 | (1,15),(7,9) | 74 | 466 |
| 3×9 | 43 | (1,19),(9,11) | 87 | 781 |
| 3×11 | 52 | (1,23),(11,13) | 102 | 1177 |
| 3×13 | 61 | (1,27),(13,15) | 117 | 1654 |
| 3×15 | 70 | (1,31),(15,17) | 132 | 2212 |
| 5×5 | 40 | (16,21),(0,1) | 84 | 667 |
| 5×7 | 55 | (24,31),(0,1) | 106 | 1327 |
| 5×9 | 70 | (32,41),(0,1) | 131 | 2212 |
| 7×7 | 76 | (38,45),(0,1) | 141 | 2629 |
| 7×9 | 97 | (50,59),(0,1) | 176 | 4372 |

In the three-row case, start with the step-one and step-two horizontal cycles on the two upper rows and chains joining cells of each column. Put an edge cover on the lower row in cyclic order of step (n−1)/2. For n≥5 omit exactly the upper vertical edge in column 1 and the middle-row edge from column 0 to column 2. For 3×3 omit both lower-row edges, leaving just the two upper triangles and the six vertical reads.

The thicker cases use the step-two splice and the same stable omission template: remove edge (0,1) and the first old-to-new edge incident to the degree-four cell (choose the last vertical matching edge in each column with the ordering given in the source). This leaves L−2 initial queries. All first pass cases then win in four legal adaptive queries. The certificate covers all assignments by XOR translation, and all candidate corrections by enumerating cut shores of size at most four. In particular, it does not assume unknown replies are fair or random.

## Verify

The following JavaScript uses BigInt cell masks and searches two omissions before certifying repair. It can test additional instances; a successful run certifies only that finite instance. Transposed instances 7×5 and 9×5 were also checked independently by the thicker-bank rule.

```js
const thick = (function solve(m,n){
const old=m-1,N=m*n,full=(1n<<BigInt(N))-1n, bits=Array.from({length:N},(_,i)=>1n<<BigInt(i)), index=new Map(bits.map((x,i)=>[x,i])), E=[];
for(let i=0;i<old;i++)for(let j=0;j<n;j++)E.push([i*n+j,i*n+(j+1)%n]);
for(let j=0;j<n;j++){let col=[];if(j===n-1){for(let i=0;i<old/2;i++)col.push([i*n+j,(i+old/2)*n+j]);}else for(let i=j%2;i<old;i+=2)col.push([i*n+j,((i+1)%old)*n+j]);const [a,b]=col.pop();E.push(...col,[a,old*n+j],[old*n+j,b]);}
const C=Array.from({length:n},(_,i)=>old*n+2*i%n);
for(let j=0;j<n-1;j+=2)E.push([C[j],C[j+1]]);E.push([C[n-2],C[n-1]]);
const high=C[n-2], Q=[];
for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)if(a%n===b%n||(a/n|0)===(b/n|0))Q.push([a,b]);
let attempts=0,best=null;
for(let i=0;i<E.length;i++)if(E[i].includes(high))for(let j=0;j<E.length;j++)if(j!==i){
 const H=E.filter((_,k)=>k!==i&&k!==j), A=Array(N).fill(0n); for(const [a,b] of H){A[a]^=bits[b];A[b]^=bits[a];}
 if(A.some(x=>!(x&(x-1n))))continue;
 const cuts=new Set([0n]);
 function del(k,d){if(!d){let unseen=full,parts=[];while(unseen){let comp=0n, q=unseen&-unseen;while(q){const bit=q&-q;q^=bit;if(comp&bit)continue;comp|=bit;q|=A[index.get(bit)]&~comp;}parts.push(comp);unseen^=comp;}
 if(parts.length>1){let xs=[0n];for(let p=0;p<parts.length-1;p++)xs=xs.concat(xs.map(x=>x|parts[p]));for(const x of xs)cuts.add((x&1n)?full^x:x);}return;}
 for(;k<=H.length-d;k++){const [a,b]=H[k];A[a]^=bits[b];A[b]^=bits[a];del(k+1,d-1);A[a]^=bits[b];A[b]^=bits[a];}}
 del(0,4);
 const lookup=new Map();
 function put(x,key,w){if(!lookup.has(key))lookup.set(key,[]);lookup.get(key).push([x,w]);}
 for(const x of cuts){const c=[];H.forEach(([a,b],k)=>{if(Number(((x>>BigInt(a))^(x>>BigInt(b)))&1n))c.push(k);});
 const s=c.length, S=new Set(c);if(s<=2)put(x,"",2-s);
 for(let u=0;u<H.length;u++){const p=1+s-2*S.has(u);if(p<=2)put(x,""+u,2-p);for(let v=u+1;v<H.length;v++){const p2=p+1-2*S.has(v);if(p2<=2)put(x,u+","+v,2-p2);}}}
 let fails=[];
 function repair(state,h){if(state.length<=1)return true;if(!h)return false;let weight=0;for(const [,b] of state)weight+=1+(b>=1?h:0)+(b>=2?h*(h-1)/2:0);if(weight>2**h)return false;
 const used=new Set();for(const [a,b] of Q){const mask=state.map(([x])=>Number(((x>>BigInt(a))^(x>>BigInt(b)))&1n)).join("");if(used.has(mask)||used.has([...mask].map(x=>1-x).join(""))||!mask.includes("0")||!mask.includes("1"))continue;used.add(mask);
 let ok=true;for(let r=0;r<2;r++){const next=state.flatMap(([x,w],k)=>{const z=w-(+mask[k]!==r);return z<0?[]:[[x,z]];});if(!repair(next,h-1)){ok=false;break;}}if(ok)return true;}return false;}
 for(const [key,state] of lookup)if(!repair(state,4))fails.push([key,state]);
 attempts++;if(!best||fails.length<best.fails.length)best={delete:[E[i],E[j]],fails,cuts:cuts.size,states:lookup.size};if(!fails.length)return {attempts,best,H};
}
return {attempts,best};});
const thin = (function solve(m,n){
const old=m-1,N=m*n,full=(1n<<BigInt(N))-1n, bits=Array.from({length:N},(_,i)=>1n<<BigInt(i)), index=new Map(bits.map((x,i)=>[x,i])), E=[];
const u=Number(globalThis.rookStep??3);for(let j=0;j<n;j++)E.push([j,(j+1)%n],[n+j,n+(j+2)%n],[j,2*n+j],[2*n+j,n+j]);const C=Array.from({length:n},(_,i)=>old*n+u*i%n);
for(let j=0;j<n-1;j+=2)E.push([C[j],C[j+1]]);E.push([C[n-2],C[n-1]]);
const high=C[n-2], Q=[];
for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)if(a%n===b%n||(a/n|0)===(b/n|0))Q.push([a,b]);
let attempts=0,best=null;
for(let i=0;i<E.length;i++)if(E[i].includes(high))for(let j=0;j<E.length;j++)if(j!==i){
 const H=E.filter((_,k)=>k!==i&&k!==j), A=Array(N).fill(0n); for(const [a,b] of H){A[a]^=bits[b];A[b]^=bits[a];}
 if(A.some(x=>!(x&(x-1n))))continue;
 const cuts=new Set([0n]);
 function del(k,d){if(!d){let unseen=full,parts=[];while(unseen){let comp=0n, q=unseen&-unseen;while(q){const bit=q&-q;q^=bit;if(comp&bit)continue;comp|=bit;q|=A[index.get(bit)]&~comp;}parts.push(comp);unseen^=comp;}
 if(parts.length>1){let xs=[0n];for(let p=0;p<parts.length-1;p++)xs=xs.concat(xs.map(x=>x|parts[p]));for(const x of xs)cuts.add((x&1n)?full^x:x);}return;}
 for(;k<=H.length-d;k++){const [a,b]=H[k];A[a]^=bits[b];A[b]^=bits[a];del(k+1,d-1);A[a]^=bits[b];A[b]^=bits[a];}}
 del(0,4);
 const lookup=new Map();
 function put(x,key,w){if(!lookup.has(key))lookup.set(key,[]);lookup.get(key).push([x,w]);}
 for(const x of cuts){const c=[];H.forEach(([a,b],k)=>{if(Number(((x>>BigInt(a))^(x>>BigInt(b)))&1n))c.push(k);});
 const s=c.length, S=new Set(c);if(s<=2)put(x,"",2-s);
 for(let u=0;u<H.length;u++){const p=1+s-2*S.has(u);if(p<=2)put(x,""+u,2-p);for(let v=u+1;v<H.length;v++){const p2=p+1-2*S.has(v);if(p2<=2)put(x,u+","+v,2-p2);}}}
 let fails=[];
 function repair(state,h){if(state.length<=1)return true;if(!h)return false;let weight=0;for(const [,b] of state)weight+=1+(b>=1?h:0)+(b>=2?h*(h-1)/2:0);if(weight>2**h)return false;
 const used=new Set();for(const [a,b] of Q){const mask=state.map(([x])=>Number(((x>>BigInt(a))^(x>>BigInt(b)))&1n)).join("");if(used.has(mask)||used.has([...mask].map(x=>1-x).join(""))||!mask.includes("0")||!mask.includes("1"))continue;used.add(mask);
 let ok=true;for(let r=0;r<2;r++){const next=state.flatMap(([x,w],k)=>{const z=w-(+mask[k]!==r);return z<0?[]:[[x,z]];});if(!repair(next,h-1)){ok=false;break;}}if(ok)return true;}return false;}
 for(const [key,state] of lookup)if(!repair(state,4))fails.push([key,state]);
 attempts++;if(!best||fails.length<best.fails.length)best={delete:[E[i],E[j]],fails,cuts:cuts.size,states:lookup.size};if(!fails.length)return {attempts,best,H};
}
return {attempts,best};});
for(const [m,n,count] of [[3,3,79],[3,5,232],[3,7,466],[3,9,781],[3,11,1177],[3,13,1654],[3,15,2212],
  [5,5,667],[5,7,1327],[5,9,2212],[7,7,2629],[7,9,4372]]) {
  globalThis.rookStep=(n-1)/2;
  const {best}= (m===3?thin:thick)(m,n);
  if (best.fails.length || best.states!==count) throw Error([m,n]);
  console.log(m,n, best.delete, best.cuts,best.states);
}
```

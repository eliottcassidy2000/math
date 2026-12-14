# The two worst Pascal lane losses need different optimal adaptive repairs

On the original 35-lane chart at 84,047, losing lane 40 or 248 drops the guaranteed number of paid drivers to 19. With the identity of the erased lane known, **eight replacement reads are necessary and sufficient after losing 40; nine are necessary and sufficient after losing 248.** This settles those two individual repairs, not a common fixed extension and not the worst adaptive cost over all possible erased lanes. It extends the [two-units-per-read bound](https://github.com/eliottcassidy2000/math/blob/006be071391ceb27421e0d01dfbda5f281df0b54/research/gilbreath_pascal_single_erasure_56_lanes_and_43_extension_barrier_20261214.md) with an exact equality criterion that reduces the eight-read search.

## When the two-for-one bound can be attained

Fix the erased old bit to its lower-weight choice. The old transcript then prescribes parity in each bucket, with 19 odd buckets. There is no unobserved bucket because the old layout contains the full mask. A minimum old completion puts one cell in each odd bucket. For t new reads, give every output cell its t-bit membership vector in those rows. A swap of two cells from a common bucket changes the new transcript by the XOR of their membership vectors. These swaps generate the old kernel. The t extra Pascal rows are independent on that kernel, so the nonzero swap syndromes span F₂^t.

Attaining the upper bound 19+2t is equivalent to **all three** conditions below.

1. Every old odd bucket has a constant membership vector. If an odd bucket splits, choose a one-cell representative and an alternate that produce a nonzero syndrome g. Extend g to a basis of swap syndromes. Applying g first, when needed, costs nothing: it moves the already selected cell. The other t−1 swaps raise the weight by at most 2(t−1).
2. The set of *distinct nonzero* swap syndromes is exactly a basis. Otherwise choose a basis out of that set. If the residual is not its full XOR, at most t−1 swaps correct it. If it is the full XOR and there is an additional syndrome, expand that syndrome in this basis: it replaces at least two terms by one, again using at most t−1 swaps.
3. The residual new syndrome is the full XOR of that basis. Under conditions 1–2, each even bucket has at most two distinct membership vectors, since three types would produce a dependent triple of distinct nonzero pair differences. Thus each even bucket contributes at most one basis direction, and contributes that direction only if it has at least two selected cells. To produce the full basis XOR needs ≥2t cells in even buckets, giving equality. This also proves sufficiency.

## Exact census and repair witnesses

For either erasure remove every candidate lane that cuts an odd bucket in its 19-payment transcript. Two surviving lanes can be in a tight repair only if on each even bucket they either leave it whole or induce the same unordered split. This is a pairwise test: if all nonconstant splits agree on a bucket its full membership vector has at most two values. Enumerate 8-cliques of that compatibility graph and test the basis and residual conditions. For lane 248 there are 57 eligible candidates and exactly 16,980 compatible 8-sets, none successful. For 40, the first success in the replay is [8,9,10,26,72,74,136,138]. Less than eight cannot recover 16 payments by the two-per-read bound.

After losing 248, the nine reads [44,45,46,172,232,300,302,376,377] succeed. The replay verifies both witnesses by independent min-weight dynamic programming on the t-bit new syndrome plus a single current-bucket parity. The larger-weight assignment of the erased bit already forces 35 payments, irrespective of new reads, so the DP need only check the lower-weight assignment to prove either witness.

The exact reachability question is the same geometry as the [Golay marked winding read](https://github.com/eliottcassidy2000/math/commit/c9647b290e026bd03afc2dfeffc7337276f3d98b): label the hidden fiber before pricing its repair. [Darby incompatible overlaps](https://github.com/eliottcassidy2000/math/commit/cab6bef115d3be713f236de2e5d591246b8f83bf) warn that local repair witnesses need not match; [the Zeckendorf activity jet](https://github.com/eliottcassidy2000/math/commit/97515b351557658eb505969130dba85fed8e9cea) suggests keeping the full shortest-correction structure rather than only rank. This is the free-input read model at one prime chart, not a claim about Gilbreath's wall.

```js


const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];



const Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511].sort((a,b)=>a-b);
const buckets=new Map(Q.map(x=>[x,[]]));for(let i=0;i<L;i++){const v=Q.filter(q=>(q&i)===i).reduce((a,b)=>a&b);buckets.get(v).push(i)}
function low(er){
 const y=new Map,ys=new Map;for(const u of Q){let v=lane[u]^(u===er),w=lane[u];for(const j of Q){if(j===u)break;if((j&u)===j){v^=y.get(j);w^=ys.get(j)}}y.set(u,+v);ys.set(u,w);}
 if([...y.values()].reduce((a,b)=>a+b,0)>[...ys.values()].reduce((a,b)=>a+b,0))return ys;return y;
}
function eligible(er){
 const y=low(er),E=[],A=new Map;
 for(let r=0;r<L;r++)if(!Q.includes(r)){
  let ok=true,non=[];
  for(const [u,B] of buckets){
   const s=B.filter(v=>(v&r)===v);if(s.length>0&&s.length<B.length){
    if(y.get(u)){ok=false;break}
    non.push([u,String(s.includes(B[0])?B.filter(t=>!s.includes(t)):s)]);
   }
  }
  if(ok){E.push(r);A.set(r,new Map(non));}
 }
 return {E,A,y};
}

function solve(er,t,limit){
 const {E,A,y}=eligible(er);const Ps=E.map(a=>E.filter(b=>b!==a&&[...A.get(a)].every(([u,s])=>!A.get(b).has(u)||A.get(b).get(u)===s)));
 let max=0,checks=0,sol=null,vis=0;
 function attained(S){
  let syn=0,seen=new Set;
  for(let j=0;j<S.length;j++){
   const v=S[j];let g=lane[v];
   for(const [u,B] of buckets)if(y.get(u)&&(B[0]&v)===B[0])g^=1;
   syn|=g<<j;
  }
  for(const [u,B] of buckets)if(!y.get(u)){
   let z=0;
   for(let j=0;j<S.length;j++)if(A.get(S[j]).has(u))z|=1<<j;
   if(z)seen.add(z);
  }
  return seen.size===t&&[...seen].reduce((a,b)=>a^b,0)===syn;
 }
 function f(S,P){
  if(sol)return;if(++vis>limit)throw Error('unexpected search cap');
  max=Math.max(max,S.length);
  if(S.length===t){checks++;if(attained(S))sol=S;return;}
  for(let i=0;i<P.length&&S.length+P.length-i>=t;i++)f(S.concat(P[i]),P.slice(i+1).filter(a=>Ps[E.indexOf(P[i])].includes(a)));
 }
 f([],E);
 return {er,t,size:E.length,max,checks,sol,vis};
}
const z40=solve(40,8,1e6),z248=solve(248,8,1e6);if(!z40.sol||z248.sol||z248.checks!==16980)throw Error('tight census');console.log([z40,z248]);
function exact(S,y){
 let syn=0;for(let j=0;j<S.length;j++)syn|=lane[S[j]]<<j;
 const N=1<<S.length;let a=new Uint8Array(N).fill(100),b=new Uint8Array(N);
 a[0]=0;
 for(const [u,B] of buckets){
  b.fill(100);
  for(const x of B){
   let d=0;for(let j=0;j<S.length;j++)d|=((x&S[j])===x)<<j;
   for(let z=0;z<N;z++){const q=a[z],s=b[z^d];a[z]=Math.min(q,s+1);b[z^d]=Math.min(s,q+1);}
  }
  if(y.get(u))[a,b]=[b,a];
 }
 return a[syn];
}

const A40=[8,9,10,26,72,74,136,138], A248=[44,45,46,232,300,302,376,377,172];
const r40=exact(A40,low(40)),r248=exact(A248,low(248));
if(r40!==35||r248!==35)throw Error("repair");
console.log({r40,r248});

```

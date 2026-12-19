# Two-hub augmentation atlas in the discriminant-725 quartic

The [five-leaf census](https://github.com/eliottcassidy2000/math/blob/4372a2a788120bad833ec2b182c936cda847c4e2/research/quartic-725-k25-leaf-edge-augmentation.md) has a sharp smaller companion. In K2,4 with extra edges on the four leaves, every proper subgraph of K4 is allowed if the hubs are nonadjacent. Adding the hub edge rules out precisely the six labeled diamonds (K4 minus one edge); every graph with at most four leaf edges survives, with maximal shapes C4 and the paw. With three or fewer leaves, even the complete leaf graph and the hub edge work. In particular K5 works in this quartic. K6 does not: delete its hub edge and it still requires the forbidden K4 leaf graph.

The test is the same as before: normalize one hub to 1, and enumerate leaf multisets from the negatives of the 162 exceptional units, retaining those for which 1 + every subset sum is a unit. Put a bit at each subset whose *unshifted* sum is also a unit. Relabel those masks by every leaf permutation. A labeled leaf graph is allowed when its connected nonempty subsets are all marked in some mask, except that the full set need not be marked when the hubs are nonadjacent. This rule comes from complementary connectivity, and the hub edge changes only the full-set requirement.

Here is a replay to append after U, O, Z, key and unit from the [complete menu reconstruction](https://github.com/eliottcassidy2000/math/blob/d9b4a13ca66fd6b41e82349c8a2013ec7fdc2356/research/lenstra-discriminant-725-exact-ten-and-affine-packs.md). Completeness of that menu is the only imported census.
```js
const V=U.map(x=>x.map(a=>-a)), memo=new Map(),add=(x,y)=>x.map((a,i)=>a+y[i]);
function ok(x){const k=key(x);if(!memo.has(k))memo.set(k,unit(x));return memo.get(k)}
const pop=x=>x?1+pop(x&(x-1)):0;
for (let b=2;b<=4;b++){
 const C=new Set();
 function run(j,S,n){
  if(n===b){let m=0;for(let h=1;h<S.length;h++)if(ok(S[h]))m|=1<<h;C.add(m);return;}
  for(let i=j;i<V.length;i++){const T=S.map(x=>add(x,V[i]));if(T.every(x=>ok(add(x,O))))run(i,S.concat(T),n+1);}
 }
 run(0,[Z],0);
 const E=[];for(let i=0;i<b;i++)for(let j=i+1;j<b;j++)E.push([i,j]);
 const P=[];function perm(a){if(a.length===b){P.push(a);return;}for(let i=0;i<b;i++)if(!a.includes(i))perm([...a,i]);}perm([]);
 const good=new Set();
 for(const c of C)for(const p of P){
  let z=0;
  for(let h=1;h<(1<<b);h++){let t=0;for(let i=0;i<b;i++)if(h>>i&1)t|=1<<p[i];if(c>>t&1)z|=1<<h;}
  good.add(z);
 }
 const N=Array.from({length:2},()=>Array(E.length+1).fill(0));
 for(let g=0;g<(1<<E.length);g++){
  const A=Array(b).fill(0);E.forEach(([i,j],k)=>{if(g>>k&1){A[i]|=1<<j;A[j]|=1<<i;}});
  let req=0;
  for(let h=1;h<(1<<b);h++){
   let q=h&-h,s=q;
   while(q){const v=q&-q;q^=v;const z=h&A[31-Math.clz32(v)]&~s;s|=z;q|=z;}
   if(s===h)req|=1<<h;
  }
  for(let i=0;i<2;i++){
   const u=i?req:req&~(1<<((1<<b)-1));
   if([...good].some(m=>(m&u)===u))N[i][pop(g)]++;
  }
 }
 const expected=b===2?"1,1;1,1":b===3?"1,3,3,1;1,3,3,1":"1,6,15,20,15,6,0;1,6,15,20,15,0,0";
 if(N.map(x=>x.join()).join(";")!==expected)throw Error([b,N]);
}
```
The full-shore toggle distinguishes the diamond at four leaves and the path at five. This is a signed classification in one quartic, not a bound for all quartic fields.

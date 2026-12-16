# A literal 32-flip quintic unit needs at least 69 slots

No distinct-slot 32-flip mask in **68 consecutive slots** has all four lower Newton grades zero and grade-five payment ±1. Thus the minimum span is at least **68**, improving the [50-slot exclusion](https://github.com/eliottcassidy2000/math/blob/802cceb76f702650e17b4c700ec4315d4d2b6cde/research/gilbreath-quintic-50-slot-phase-extremum-excluded-by-quartic.md). A separate reflection search rejects every mirror-symmetric 32-flip unit through **span 75**. The [constructed span-247 unit](https://github.com/eliottcassidy2000/math/blob/ecbc7a8960a9ef04ff30e8059e11272f03d55e6d/research/littlewood-gilbreath-literal-newton-units-optimal-support-grades-five-eleven.md) is an upper bound, not asserted to have minimum span.

## Exact phase quota and moment matching

At minimum odd support, P(−1) has absolute value 32, so all 16 additions are on one parity and the 16 drops on the other. Translate the least address to 0 and swap signs if necessary to make site 0 an addition. Let (h₀,h₁,h₂) be the signed mod-three counts. At a primitive cube root ω, P(ω) has exact (1−ω)-adic valuation five, because P=(X−1)^5Q and Q(1)=±1. Its coefficients in the basis 1,ω are h₀−h₂ and h₁−h₂. Both are divisible by nine, and after dividing by nine their sum is 0 mod 3. With h₀+h₁+h₂=0 this gives nine dividing h₂ and then all three hᵢ. Each is between −16 and 16, and they are not identically zero. They must therefore be a permutation of **(9,0,−9)**.

For each phase permutation, enumerate the possible addition quotas across the three mod-three classes. The removal quotas are forced by subtracting the signed phase vector. List all choices within each of the six classes, locking site 0 in its class. Hash the five ordinary power sums of the resulting addition lists; test removal lists with the same first four and fifth shifted by ±120. These are exact integer keys, not modular equality surrogates. There are **61** quota charts and **28,870,402** addition versus **42,292,558** removal lists at width 68, with no match.

If the masks are reflected copies, the span S must be odd for reflection to swap parity, and the center is S/2 after normalization. For an even selected address x write t=2x−S. Select 16 such doubled radii with sums of t and t³ zero and t⁵=±1920. The reflected list makes all even moment differences zero, and the fifth difference in ordinary addresses is the doubled-coordinate sum divided by 16. Split those selectable sites into two halves and match their signed Taylor data. Checking odd S=67,69,71,73,75, together with the global width-68 exclusion, rejects the whole mirror-symmetric range. It does not reject non-reflected masks at those larger spans.

## Replay

```js
function search(W) {
 const P=Array.from({length:2},(_,e)=>Array.from({length:3},(_,r)=>Array.from({length:W},(_,j)=>j).filter(j=>j%2===e&&j%3===r)));
 const V=Array.from({length:W},(_,i)=>[i,i*i,i**3,i**4,i**5]);const C=new Map();
 function lists(e,r,k){
  const key=[e,r,k].join(","),a=P[e][r],z=[],req=e===0&&r===0;
  if(C.has(key))return C.get(key);
  function rec(i,t,Q){if(!t){z.push(Q);return;}for(let j=i;j<=a.length-t;j++)rec(j+1,t-1,Q.map((q,k)=>q+V[a[j]][k]));}
  if(!req)rec(0,k,[0,0,0,0,0]);else if(k)rec(1,k-1,[0,0,0,0,0]);C.set(key,z);return z;
 }
 let stats=[0,0,0],hits=0;
 for(let u=0;u<3;u++)for(let v=0;v<3;v++)if(v!==u){
  const d=[0,0,0];d[u]=9;d[v]=-9;
  for(let i=0;i<=P[0][0].length;i++)for(let j=0;j<=P[0][1].length;j++){
   const a=[i,j,16-i-j],b=a.map((n,k)=>n-d[k]);
   if(a.some((n,k)=>n<0||n>P[0][k].length)||b.some((n,k)=>n<0||n>P[1][k].length)||i===0)continue;
   stats[0]++;const A=a.map((n,k)=>lists(0,k,n)),B=b.map((n,k)=>lists(1,k,n)),T=new Set();
   function bank(L,cb){for(const x of L[0])for(const y of L[1])for(const z of L[2])cb(x[0]+y[0]+z[0],x[1]+y[1]+z[1],x[2]+y[2]+z[2],x[3]+y[3]+z[3],x[4]+y[4]+z[4]);}
   bank(A,(a,b,c,d,e)=>{stats[1]++;T.add(a+","+b+","+c+","+d+","+e);});
   bank(B,(a,b,c,d,e)=>{stats[2]++;const p=a+","+b+","+c+","+d+",";if(T.has(p+(e-120))||T.has(p+(e+120)))hits++;});
  }
 }
 return {W,stats,hits};
}
function reflected(S){
 const v=Array.from({length:(S+1)/2},(_,i)=>4*i-S),h=v.length>>1;
 const walk=(L,see)=>{
  function rec(j,k,a,b,c){if(j===L.length){see(k,a,b,c);return;}rec(j+1,k,a,b,c);if(k<16){const z=L[j];rec(j+1,k+1,a+z,b+z**3,c+z**5);}}
  rec(0,0,0,0,0);
 };
 const M=new Set();let hits=0;
 walk(v.slice(0,h),(k,a,b,c)=>M.add([k,a,b,c].join(",")));
 walk(v.slice(h),(k,a,b,c)=>{const key=[16-k,-a,-b].join(",")+",";
  if(M.has(key+(1920-c))||M.has(key+(-1920-c)))hits++;});
 return hits;
}
const a=search(68);
if(a.hits||String(a.stats)!=="61,28870402,42292558")throw Error("general exclusion");
for(let s=67;s<=75;s+=2)if(reflected(s))throw Error("reflection exclusion");
console.log(a);
```

Only small exact ordinary power sums occur in the replay; no floating-point tolerance is used. The phase restriction is a pruning lemma, not by itself a physical realization or exclusion.

## Exact minimum for differencing one reflected quartic unit

There is a separate sharp **upper-construction** result. If the quintic unit must be obtained by subtracting adjacent translates of the *same reflected 16-flip quartic unit*, the minimum span is exactly **247**. Reflected 16-site units have four even and four odd positive radii (the center cannot be selected because each side has even size). Their squared sums agree and fourth powers differ by ±12. Adjacent translates are disjoint precisely when no even radius and odd radius differ by one. Through radius 123 there are exactly two units up to exchanging signs: the known radius-79 pair, excluded because 35 and 36 are consecutive, and the radius-123 pair in the span-247 construction. This is not an upper-bound restriction on arbitrary fifth-grade masks.

```js
function adjacentSafe(H=123){
const M=new Map(),n=1000000000;
function sweep(p,put){
 for(let a=p||2;a<=H;a+=2)for(let b=a+2;b<=H;b+=2)for(let c=b+2;c<=H;c+=2)for(let d=c+2;d<=H;d+=2){
 const R=[a,b,c,d],s=R.reduce((t,x)=>t+x*x,0),q=R.reduce((t,x)=>t+x**4,0);put(n*s+q,R);
 }}
sweep(0,(k,R)=>{const t=M.get(k);if(t)t.push(R);else M.set(k,[R]);});
const all=[],safe=[];sweep(1,(k,O)=>{for(const d of [-12,12])for(const E of M.get(k+d)??[]){
 const x={E,O,sign:d/12,radius:Math.max(...E,...O)};
 all.push(x);if(E.every(a=>O.every(b=>Math.abs(a-b)!==1)))safe.push(x);
}});
return {all,safe};
}
const a=adjacentSafe();
if(String(a.all.map(t=>t.radius))!=="79,123"||String(a.safe.map(t=>t.radius))!=="123")throw Error("reflected derivative");
```

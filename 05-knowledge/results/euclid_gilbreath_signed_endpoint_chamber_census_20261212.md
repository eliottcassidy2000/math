# Counting endpoint-only signed chambers by absolute coefficient profiles

The [dyadic existence theorem](https://github.com/eliottcassidy2000/math/commit/ea541fa27d65502061cf13541a1c15eaab9a164a) constructs exceptional sign chambers on which a whole difference cone reads only its endpoints. Here is an exact counting dictionary, with no testing of real seeds. At depth 4 there are 80 of 1024 chambers. At depth 8 there are **25,775,616 of 68,719,476,736**, a fraction 50343/2^27. These are unweighted counts of strict marked sign chambers, not probabilities under a uniform box of raw inputs.

## All sign assignments are realizable

There are n(n+1)/2 comparisons in a depth-n cone. (The early [sign matrix audit](https://github.com/eliottcassidy2000/math/blob/7b56d68c2a251a26011475cdf0735dd6101a906b/05-knowledge/results/forest_20260926_gilbreath.md) uses the same signed coordinates.) Choose the last apex positive. Given a positive row u and its desired parent comparison signs sigma, rebuild the parent by setting successive signed gaps to sigma_i u_i and adding a common constant large enough to make the whole parent positive. Iterate to the raw row. All prescribed comparisons are strict. For fixed signs, the inequalities are linear strict inequalities in the raw inputs and their intersection with the positive orthant is convex, so each sign assignment specifies a single full-dimensional chamber.

## Absolute coefficient Markov chain

Read the transpose of the signed comparison matrices from the apex backwards. Start with absolute coefficient profile (1). At length m, the next row signs multiply the coefficients by independent signs before taking the adjoint of first difference. The two boundary magnitudes are retained; each internal output is either the sum or the absolute difference of the two adjacent magnitudes a_(i-1),a_i. For positive adjacent magnitudes the options are distinct. Relative signs on the edges of a path are free and independent: prescribing them leaves exactly two assignments of the m vertex signs. If one or both magnitudes are zero, both relative signs give the same output. Thus each allowed transition has multiplicity 2^(m-k), where k is the number of adjacent pairs with both entries nonzero. This transition depends only on the absolute profile, not its preexisting signs. The endpoint event is the last profile (1,0,...,0,1). Since the signed coefficient sum is zero, the two endpoint signs then must be opposite.

There is also an inverse enumeration. For a proposed next profile b, choose signs on its positive entries, with the first sign positive by global negation. Keep only signed words of sum zero. The magnitudes of the successive cumulative sums, excluding the final zero, give exactly the possible previous profiles a; deduplicate them, because multiplicity is already accounted for by the forward formula. Discard the profiles whose parity does not match the appropriate binomial row by Lucas's theorem. This allows meet-in-the-middle counting and explains why non-dyadic depths have zero count.

At depth 8 the first four forward profile-set sizes are 1,2,4,26; the four backward sizes are 1,14,30,30. The intersection has 26 profiles. Every split after one through seven steps gives the same integer count. At depth 4 direct enumeration of all 1024 signed matrix products verifies 80. Larger depths need better state compression; this note makes no depth-16 claim.

```js

const key=a=>a.join(","), arr=s=>s.split(",").map(Number);
function F(a){
const res=[],b=Array(a.length+1);b[0]=a[0];b[b.length-1]=a.at(-1);let k=0;for(let i=1;i<a.length;i++)if(a[i]&&a[i-1])k++;
const w=1n<<BigInt(a.length-k);
function step(i){if(i===a.length){res.push([key(b),w]);return;}
b[i]=Math.abs(a[i]-a[i-1]);step(i+1);if(a[i]&&a[i-1]){b[i]=a[i]+a[i-1];step(i+1);}}
step(1);return res;}
function B(b){
const res=new Set(),a=Array(b.length-1),h=b.length-2,rem=Array(b.length+1).fill(0);
for(let i=b.length-1;i>=0;i--)rem[i]=rem[i+1]+b[i];
function step(i,s){if(Math.abs(s)>rem[i])return;if(i===b.length){if(s===0)res.add(key(a));return;}
for(const e of b[i]?[1,-1]:[1]){const t=s+e*b[i];if(i<a.length){if((Math.abs(t)&1)!==+((i&h)===i))continue;a[i]=Math.abs(t);}step(i+1,t);}}
a[0]=b[0];step(1,b[0]);return res;}
function count(n,mid,logging=false){
let f=new Map([["1",1n]]),b=new Map([[key(Array.from({length:n+1},(_,j)=>+(j===0||j===n))),1n]]);
let fw=[],bw=[];
for(let i=0;i<mid;i++){const r=new Map;for(const [x,u] of f)for(const [y,w] of F(arr(x)))r.set(y,(r.get(y)??0n)+w*u);f=r;fw.push(f.size);if(logging)notify({dir:"f",i,len:f.size});}
for(let i=n;i>mid;i--){const r=new Map;for(const [x,u] of b)for(const y of B(arr(x))){let a=arr(y),k=0;for(let j=1;j<a.length;j++)if(a[j]&&a[j-1])k++;const w=1n<<BigInt(i-k);r.set(y,(r.get(y)??0n)+w*u);}b=r;bw.push(b.size);if(logging)notify({dir:"b",i,len:b.size});}
let z=0n,s=0;for(const [x,u] of f)if(b.has(x)){z+=u*b.get(x);s++;}
return {n,mid,fw,bw,s,z:z.toString(),denom:(1n<<BigInt(n*(n+1)/2)).toString()};}

for(let m=1;m<=7;m++) if(count(8,m).z!=="25775616") throw Error("depth 8");
if(count(4,2).z!=="80") throw Error("depth 4");
console.log(count(8,4));
```

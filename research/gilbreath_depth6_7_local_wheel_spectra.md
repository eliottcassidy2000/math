# Depth-six and depth-seven local wheel spectra

Extend the [depth-five span enumeration](https://github.com/eliottcassidy2000/math/blob/6f44280a930db589c46351510e2817756c0c7f7e/research/gilbreath_depth_five_exact_seven_wheel_span_thresholds.md). Use 7, 8, or 9 ordered labels, with a word of nonzero mod-3 residues, and 6, 7, or 8 positive half-gaps. The corresponding absolute-difference apex depths are 5, 6, 7 in the half-gap array. The offsets must avoid full coverage mod 5 and 7. Together with the supplied mod-3 chart and odd labels, this is full *admissibility* for these sizes: all other primes exceed the number of sites. It is not a proof that an admissible word occurs consecutively.

- Exactly 124, 252, and 508 mod-three words admit a divisible-by-three (even an exact-zero) apex. The four impossible words at each size are the single unlike residue at either endpoint. In those cases the gap row has just one nonmultiple of 3, at an endpoint; after each fold it remains the unique nonmultiple at an endpoint.
- Adding the seven-wheel beyond the five-wheel raises the minimum half-span for a multiple of 3 in **6, 22, and 54** words, respectively. It raises the minimum half-span for a multiple of six in **none**. For every attainable word the admissible minimum for a multiple of six already admits exact zero.
- At depth seven, parity explains which mod-three minima cannot be mod-six minima. Lucas gives all odd binomial coefficients at depth 7, so apex parity is the parity of the half-span S. In the **46** words with odd minimum S, the least even S is exactly S+3, because the endpoint residues prescribe S modulo 3. Replay verifies exact zero at this next even span in all 46. The remaining 462 words attain exact zero already at their even mod-three minimum. Maximal exact-zero half-spans over the attainable words are 23,25,32 respectively.
- Actual-prime examples: for word 11212122 at depth six, the joint wheel raises S=14 to S=20; 1459–1499 attains apex 3 at S=20, and 23041–23087 attains exact zero at the sharp S=23. For word 121112112 at depth seven, 31147–31193 attains 3 at S=23 and 709–761 attains zero at S=26. A scan to 25 million finds consecutive-prime realizations of all three reported admissible minima in 20 of 22 affected depth-six words and 30 of 54 affected depth-seven words. The other cases are only certified for the admissible integer model, not ruled out on actual primes.

## Replay
Each branch enumerates positive half-gaps up to a given half-span cap. Its wheel masks are partial-sum offsets of the full gaps. Since every admissible attainable minimum is witnessed below the cap and the four exceptions have the endpoint certificate, these are exact minima. The optional actual-prime scan outputs the first witnesses found and explicit missing entries.

```js
const data=(()=>{
function scan(n,B) {
const W=1<<n, result=Array.from({length:W},()=>Array(7).fill(null)),G=[],T=new Uint8Array(n-1);
const Q=[5,7,11].filter(p=>p<=n);
function run(s,h,mask,masks,b){
if(h===n-1){for(let i=0;i<h;i++)T[i]=G[i];for(let m=h-1;m;m--)for(let i=0;i<m;i++)T[i]=Math.abs(T[i+1]-T[i]);
let v=T[0];if(v%3)return;
let k=result[b],w=Q.map((q,i)=>masks[i]!==((1<<q)-1));const all=w.every(Boolean);
function mark(i){if(!k[i]||k[i][0]>s)k[i]=[s,G.slice(),v]}
mark(0); if(w[0])mark(1);if(w[0]&&w[1])mark(2);if(all){mark(3);if(v%6===0)mark(4);if(!v)mark(5);}
if(w[0]&&w[1]&&v%6===0)mark(6);return;
}
for(let x=1;x<=B-s-(n-2-h);x++){const t=s+x,r=(mask+2*x)%3;if(!r)continue;G.push(x);run(t,h+1,r,masks.map((v,i)=>v|1<<(2*t%Q[i])),(b<<1)|(r-1));G.pop();}
}
for(let i=1;i<=2;i++)run(0,0,i,Q.map(()=>1),i-1);
const word=i=>i.toString(2).padStart(n,"0").replace(/./g,x=>String(+x+1));
const bad=[],counts=Array(7).fill(0),max=Array(7).fill(0),raised=[];
for(const [i,x] of result.entries()){
if(!x[5])bad.push(word(i));
for(let j=0;j<7;j++)if(x[j]){counts[j]++;max[j]=Math.max(max[j],x[j][0]);}
if(x[1]&&x[2]&&x[1][0]<x[2][0])raised.push([word(i),x[1][0],x[2][0],x[4][0],x[5][0]]);
}
return {counts,max,bad,raised,result};
}
return [scan(7,28),scan(8,32),scan(9,36)]
})();
const assert=b=>{if(!b)throw Error("claim")};
const expected=[[124,6,23,6],[252,22,25,3],[508,54,32,46]];
for(const [i,z] of data.entries()){
 const [n,raised,peak,step]=expected[i], poss=z.result.filter(x=>x[4]);
 assert(poss.length===n&&z.bad.length===4&&z.raised.length===raised&&z.max[5]===peak);
 assert(poss.every(x=>x[4][0]===x[5][0]&&x[4][0]===x[6][0]));
 assert(poss.filter(x=>x[3][0]+3===x[4][0]).length===step);
 if(i===2)assert(poss.every(x=>x[4][0]===x[3][0]+3*(x[3][0]%2)));
}
const check=(z=>{
const cap=25000000,S=new Uint8Array((cap>>1)+1),p=[];
for(let i=3;i*i<=cap;i+=2)if(!S[i>>1])for(let j=i*i;j<=cap;j+=2*i)S[j>>1]=1;
for(let i=11;i<=cap;i+=2)if(!S[i>>1])p.push(i);
return [8,9].map((n,i)=>{const Z=z[i+1],R=Z.raised, T=new Map(R.map((x,j)=>[x[0],j])); const hit=R.map(()=>[0,0,0]), W=new Uint8Array(n-1);
for(let j=0;j<=p.length-n;j++){
 const h=(p[j+n-1]-p[j])/2;if(h>Z.max[5])continue;
 let k="";for(let l=0;l<n;l++)k+=p[j+l]%3;const idx=T.get(k);if(idx===undefined)continue;
 const a=R[idx];if(h!==a[2]&&h!==a[3]&&h!==a[4])continue;
 for(let l=0;l<n-1;l++)W[l]=(p[j+l+1]-p[j+l])/2;
 for(let m=n-2;m;m--)for(let k=0;k<m;k++)W[k]=Math.abs(W[k+1]-W[k]);
 if(h===a[2]&&W[0]%3===0&&!hit[idx][0])hit[idx][0]=p[j];
 if(h===a[3]&&W[0]%6===0&&!hit[idx][1])hit[idx][1]=p[j];
 if(h===a[4]&&!W[0]&&!hit[idx][2])hit[idx][2]=p[j];
}
return R.map((v,i)=>v.concat(hit[i]));
})
});
const got=check(data);
assert(got.map(x=>x.filter(y=>y.slice(5).every(Boolean)).length).join()==="20,30");
console.log(got);
```

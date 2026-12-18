# Least drift attaining initial height 18

Euler [attained the minimum initial height](https://github.com/eliottcassidy2000/math/blob/ca9c156e8de0512ed6b24fa6be8f0f07555f5195/research/gilbreath-affine-smooth-drift-minimum-initial-pair.md) in the depth-six, two-distinct-even-height affine wheel model. Among *all* positive drifts attaining that initial height, the least one is
```
h = 2^8 · 3^93 · 5^27
  = 449476273228394003866324867145293499338377233505249023437500000000.
```
Use initial heights u=12,v=18 in that order and mask 232 (the complementary mask to 23). This is an exact lexicographic optimum: first minimize the peak initial height, then the positive drift. It is not a claim about occurrences on actual primes.

The [prior low-wheel audit](https://github.com/eliottcassidy2000/math/blob/40dede8d8ebe570be823566234213c7b89c8869d/research/gilbreath-affine-drift30-global-initial-height.md) limits peak 18 to (12,18) and masks 23 or 232. Both have initial block sum 120. Every prime divisor of h must divide 120 (else block starts alone fill its residue field), and 30 divides h by the earlier mod-3 and mod-5 exclusion. Thus h=2^a3^b5^c with a,b,c≥1. The p=2,3,5 prefix conditions hold for both masks: at 2 and 3 all offsets vanish, and mod 5 the prefix omits some residue. For any other prime, use the five-shift test with D=6/h for mask 23, −6/h for mask 232. For p>4096 the uniform five-shift Weil bound applies. This makes the whole certificate finite.

**Complete replay.** The registers at p=7,11,13 have joint exponent period lcm(6,10,12)=60. For either sign the preliminary filter leaves 600 triples in the period cube. The exact BigInt inequalities then enumerate all lifts with h at most the displayed cap. The sole winner is the cap itself in mask 232. Of the primes 7≤p≤4096, only 31 ever forbid a nonzero D, with last such prime 277. The finite count can be reproduced without relying on this deletion rule.
```js
const QMAX=4096,C=new Uint8Array(QMAX+1),W=[],S=[0,1,2,3,3];
const mod=(x,p)=>(x%p+p)%p;
const pow=(x,n,p)=>{let y=1;for(;n;n>>=1,x=x*x%p)if(n&1)y=y*x%p;return y;};
for(let p=2;p<=QMAX;p++)if(!C[p]){
 for(let j=p*p;j<=QMAX;j+=p)C[j]=1;
 if(p<7)continue;
 const Q=new Uint8Array(p).fill(1),T=new Uint8Array(p);
 for(let z=0;z<p;z++)Q[z*z%p]=0;
 for(let d=1;d<p;d++){
  const A=S.map((s,r)=>mod(r*(r-8)+8*d*(r-2*s),p));
  for(let x=0;x<p;x++)if(A.every(a=>Q[(x+a)%p])){T[d]=1;break;}
 }
 if(!T.slice(1).includes(0))continue;
 const K=[2,3,5].map(x=>{
  const v=[1], t=pow(x,p-2,p);
  for(let j=1;j<p-1;j++)v.push(v.at(-1)*t%p);
  return v;
 });
 W.push([p,T,K]);
}
if(W.length!==31||W.at(-1)[0]!==277)throw Error('wheel census');
const valid=(a,b,c,sign,J=0,K=W.length)=>{
 for(let i=J;i<K;i++){
  const [p,T,[U,V,Z]]=W[i],q=p-1;
  const d=6*U[a%q]*V[b%q]%p*Z[c%q]%p;
  if(!T[sign===1?d:p-d])return false;
 }
 return true;
};
const H=2n**8n*3n**93n*5n**27n;
const powers=b=>{const t=[1n];while(t.at(-1)*b<=H)t.push(t.at(-1)*b);return t;};
const [U,V,Z]=[2n,3n,5n].map(powers),hits=[];
for(const sign of [1,-1]){
 let count=0;
 for(let a=1;a<=60;a++)for(let b=1;b<=60;b++)for(let c=1;c<=60;c++){
  if(!valid(a,b,c,sign,0,3))continue;
  count++;
  if(a>=U.length||b>=V.length||c>=Z.length)continue;
  for(let x=a;x<U.length&&U[x]*V[b]*Z[c]<=H;x+=60)
   for(let y=b;y<V.length&&U[x]*V[y]*Z[c]<=H;y+=60)
    for(let z=c;z<Z.length&&U[x]*V[y]*Z[z]<=H;z+=60)
     if(valid(x,y,z,sign,3))hits.push([sign,x,y,z]);
 }
 if(count!==600)throw Error(count);
}
if(JSON.stringify(hits)!=='[[-1,8,93,27]]')throw Error(hits);
```
Directly simulating the eight phases and p block returns for each of the 564 primes through 4096 independently confirms the winning tape. Searching mask 23 alone with the same bounded procedure (cap 2^393·3^107·5^16) gives its own substantially larger least drift.

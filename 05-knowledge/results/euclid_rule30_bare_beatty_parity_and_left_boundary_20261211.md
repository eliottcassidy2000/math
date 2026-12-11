# Beatty carries and the opposite rim obstruct bare Rule 30 embeddings

The one-vertex-per-row tournament has i→j for i<j iff B_(j−1)(i)=1. This is the **one-vertex** bare tower, not the different two-wing fold. Here every fixed address B_t(i) has a pure dyadic temporal period; B_t(0)=1 and B_t(1)=t mod 2. The [previous inverse-tail argument](euclid_rule30_bare_tower_odd_affine_embedding_obstruction_20261211.md) rules out every odd integer slope above one.

**New all-order obstruction.** No induced self-embedding is eventually floor(alpha n+beta) if alpha>1 is irrational, or if alpha=p/q is reduced and q is even or q>2^v, where v=v₂(p). In particular all rational slopes with odd numerator are now excluded. The obstruction comes from a Rule 30 temporal parity test, not a finite search.

## Address 1 forces image times for opposite parities to separate

For sufficiently large j, f(j)>f(1) and arc preservation gives (j−1) mod 2 = B_(f(j)−1)(f(1)). Let Q be the dyadic period of the right-hand trace. Image times arising from opposite parities of j must therefore be disjoint modulo Q.

For irrational alpha, j of either parity makes floor(alpha j+beta) hit every residue modulo Q infinitely often: after division by Q this is an irrational rotation hitting any interval of length 1/Q. This is impossible.

Write a rational schedule as f(j)=floor((p j+u)/q), u=floor(q beta). If q is even, p is odd. On any class j=qn+r, the arithmetic progression f(j) visits all residues modulo Q, while j has fixed parity. Take r=0 and r=1 for a contradiction.

For odd q, write p=2^v h with h odd. Choose an integer r(t) with h r(t)=q ell(t)+t, possible because gcd(h,q)=1. For j=q n+r(t), put H=h n+ell(t). Then
```
f(j) = 2^v H + floor((2^v t+u)/q)
j mod 2 = (H+t) mod 2 .
```
If q>2^v, the floor term increases by only 2^v in q steps, so some consecutive t,t+1 have identical floor values. In their two progressions choose H to have the same residue modulo 2Q; h is odd, so both choices occur arbitrarily late. The two image times agree modulo Q, but the two source times have opposite parity. This proves the obstruction, with no restriction on the intercept. Taking v=0 disposes of odd p with q>1; the older inverse-tail argument covers q=1.

## The opposite rim excludes doubling outright

For an eventual integer schedule f(j)=p j+c, equality of arcs for each fixed sufficiently large i initially holds for large j. Both sides are periodic in j, so the identity extends to every integer time t=j−1:
```
B_t(i) = B_(pt+p+c−1)(p i+c).
```
At t=−1 the source all-ones row cannot equal a finitely supported target on infinitely many addresses, so c≤0. Now use i=2t, the far occupied rim of the physical row. Its image has to lie within the target's support, which gives c≥2−2p.

Put L_t(s)=B_t(2t−s), and set L_t(s)=0 for negative s at nonnegative times. At any fixed s and all sufficiently large physical t the identity demands
```
L_t(s) = L_(pt+p+c−1)(p s+2p+c−2).
```
The four-column left register initialized at 1 goes 1,7,3,11,3,11,… in packed form, using X↦(X<<2) XOR ((X<<1) OR X). For p=2 the only c are −2,−1,0. At s=1, c=−2 compares the constant-one column to the late zero column 2. At s=1, c=−1 compares it to column 3 sampled at even times, also zero. At s=−1, c=0 compares zero with the constant-one extreme. Thus doubling with **any intercept** is impossible, without a late-orbit heuristic.

More generally, suppose the eventual period of the left prefix through index 5p−2 divides p. At s=3 the target address is 5p+c−2∈[0,5p−2]; sampling its trace in steps of p is constant, whereas source column 3 alternates. This excludes that p. The following exact prefix replay already rules out all 32,896 admissible slope/intercept pairs for even p≤256 (and finds no need for source offset beyond six).

```js
const W=3073,mask=(1n<<BigInt(W))-1n;
const rows=[],seen=new Map();let x=1n;while(!seen.has(x)){seen.set(x,rows.length);rows.push(x);x=((x<<2n)^((x<<1n)|x))&mask}
const a=seen.get(x),P=rows.length-a;
const left=(t,s)=>s<0?0:Number((rows[a+((t-a)%P+P)%P]>>BigInt(s))&1n);
const records=[],escape=[];
for(let p=2;p<=256;p+=2){
 const fails=[];for(let c=2-2*p;c<=0;c++){
  let hit=null;
  OUT:for(let s=-1;s<=10;s++)for(let t=2*a;t<2*a+P;t++){
   const z=p*s+2*p+c-2,tt=p*t+p+c-1;
   if(left(t,s)!==left(tt,z)){hit=[c,s,t%P];break OUT;}
  }
  if(hit)fails.push(hit);else escape.push([p,c]);
 }
 records.push([p,fails]);
}
console.log({a,P,escape,small:records.slice(0,3),maxS:Math.max(...records.flatMap(([p,fs])=>fs.map(q=>q[1])))});

```


## Exact finite completion through numerator 1024

By the all-order theorem only even p and odd q<2^v₂(p) need testing. For each such reduced pair put u=qb+k (0≤k<q). At time t=−1, compare virtual large vertices in the residue class j=0 mod q: periodic time extension gives B_(-1)(i)=B_(b−1)(f(i)), so b≤0. For t+1 a large multiple of q, the far occupied rim i=2t must map to a supported address. Its target left offset is b−2−floor((k−2p)/q), hence b≥2+floor((k−2p)/q). This leaves a finite interval of intercepts with no assumptions about the first vertices.

For arbitrary large t and fixed s, the same extension on the time class of j=t+1 gives
L_t(s) = L_(F(t+1)−1)(2F(t+1)−2−F(2t−s)), where F(n)=floor((p n+u)/q). Shifting t by qP leaves the target address and both eventual phases unchanged, where P is the exact period of the left prefix. The following replay detects a recurring mismatch for every one of 2,663,783 slope/intercept cases on 2,495 remaining reduced slopes. The 12,289-column prefix enters a 16-cycle at time 16,388. Source offsets −2 through 8 suffice. Together with the all-order obstruction this excludes **every rational Beatty slope greater than one with reduced numerator at most 1024**, for every intercept.

```js
const M=1024,W=12289,mask=(1n<<BigInt(W))-1n;
const rows=[],seen=new Map();let x=1n;
while(!seen.has(x)){seen.set(x,rows.length);rows.push(x);x=((x<<2n)^((x<<1n)|x))&mask;}
const a=seen.get(x),P=rows.length-a,cycle=rows.slice(a).map(x=>Uint8Array.from({length:W},(_,i)=>Number((x>>BigInt(i))&1n)));
const L=(t,s)=>{if(s<0)return 0;if(s>=W)throw Error('range');return cycle[((t-a)%P+P)%P][s]};
const gcd=(a,b)=>b?gcd(b,a%b):a;
let covered=0,maxS=-1,maxTest=0,count=0;const escape=[];
for(let p=2;p<=M;p+=2)for(let q=1;q<(p&-p)&&q<p;q+=2)if(gcd(p,q)===1){
 count++;
 for(let k=0;k<q;k++){
  const low=2+Math.floor((k-2*p)/q);
  for(let b=low;b<=0;b++){
   const u=q*b+k;let witness=null;
   OUT:for(let t=0;t<q*P;t++)for(let s=-2;s<=8;s++){
    const tt=Math.floor((p*(t+1)+u)/q)-1;
    const h=2*tt-Math.floor((p*(2*t-s)+u)/q);
    if(L(t,s)!==L(tt,h)){witness=[s,t];break OUT;}
   }
   if(witness){covered++;maxS=Math.max(maxS,witness[0]);maxTest=Math.max(maxTest,witness[1]);}
   else escape.push([p,q,b,k]);
  }
 }
}
console.log({a,P,count,covered,maxS,maxTest,missing:escape.length,first:escape.slice(0,25)});

```

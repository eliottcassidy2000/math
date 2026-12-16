# A two-block delay lifts the signed seam to 25·359

Continue the [727 comparison](https://github.com/eliottcassidy2000/math/blob/189046ed1236ad3a5d9e34a9e58e574dfc0f5200/research/collatz-fixed-pair-next-signed-727-seam.md) one more full 110 block. Now compare times 3i+2 and 3i+12, with i≤k−4, on the same signed rail. The sizes are 64Z_i−39s and (729/16)Z_i−19s. Their cross-difference is −8975s, with 8975=25·359. Since 64, 729 and 16 are units at both primes, the gcd is exactly gcd(64Z_i−39s,8975). This is a named table comparison, not a new meeting.

## The 5-adic lift really changes the clock

At 5, Z multiplies by 3 per block, of order 4; at 25, it multiplies by 23, of order 20. The target at 25 is simply Z≡s. The fixed Pell seed B is always a unit at 5: mod 5 its numerator is 3v²+1, nonzero for each square residue. In every four candidate windows exactly one hits a given sign mod 5, but only one of every five such windows lifts that same sign mod 25. In particular the two displayed phase clocks do not collapse to a single 5-read. At 359 the block multiplier has order 179, as does the Pell clock (direct modular replay), and ±39/64 are on different orbits. Of 179 Pell phases, 87 admit plus, 90 minus, and two have zero B and never admit either.

The 20- and 179-window clocks are coprime. For any seed phase admitting a sign at 359, exactly one window mod 3580 hits full 8975 for that sign. Keeping the dyadic phase e mod 4 fixed, there are 895 exponent phases in this joint ledger: 435 plus, 450 minus and ten with no seam. The maximum first full-lift window is 3572 in the even-mod-4 classes and 3567 in the odd classes. These are maxima in the residue ledger, not claims about a short orbit actually reaching them.

## Least actual seeds

Testing the same eight exponent classes and exact dyadic condition as for the 47 and 727 certificates gives both minima at rung 7 (all windows, no optional parity restriction):

| sign | exponent e | i | times |
|---|---:|---:|---|
| minus | 585492760867265557 | 3 | 11 and 21 |
| plus | −941594800024453736 | 0 | 2 and 12 |

The enumeration order is by |e|, which strictly orders seed heights in these classes. Shifts −20000,…,20000 contain every representative of absolute size at most either result. The replay also checks both raw table sizes directly modulo 8975.

```js
const E=[4920977179n,13043710528n,5666050279n,12298637428n];
const F=[23573n,64920n,89109n,130456n];
const P=14755320499n,J=3n**20n,K=92064214136n,A=P-1n,T=131072n,N=A*T/2n,M=2n**100n;
const abs=x=>x<0n?-x:x,m=(x,p)=>(x%p+p)%p;
function clock(e,p){
 let a=1n,b=1n,c=5n,d=e<0n?-2n:2n;
 for(e=abs(e);e;e>>=1n){
  if(e&1n)[a,b]=[m(a*c+6n*b*d,p),m(a*d+b*c,p)];
  [c,d]=[m(c*c+6n*d*d,p),m(2n*c*d,p)];
 }return [a,b];
}

const tab=(p,q,period)=>{
const inv=a=>{let z=1n;while(m(a*z,p)!==1n)z++;return z;};const iv=inv(64n),g=9n*inv(8n)%p,pp=inv(P);
const out=[];for(let e=0n;e<BigInt(period);e++){let [,v]=clock(e,p);const B=m(pp*(8n*J*v*v+K),p);let z=m(B*9n*iv,p), a=[null,null];
for(let i=0;i<q;i++,z=z*g%p)for(let s=0;s<2;s++)if(z===m((s?-39n:39n)*iv,p))a[s]=i;
out.push(a);}
return out;
};
const a=tab(25n,20,20),b=tab(359n,179,179);
const c=Array.from({length:3580},(_,e)=>a[e%20].map((x,j)=>{const y=b[e%179][j];if(y===null)return null;while(x%179!==y)x+=20;return x;}));
const out=[];for(let r=0;r<4;r++){const T=c.filter((_,e)=>e%4===r);out.push([r,Math.max(...T.flat().filter(x=>x!==null)),...([0,1].map(j=>T.filter(t=>t[j]!==null).length)),T.filter(t=>t.every(z=>z===null)).length]);}
const S=[];for(const a of E)for(const b of F){if((a-b)%2n)continue;let e=a;while(m(e,T)!==b)e+=A;for(let j=-20000n;j<=20000n;j++)S.push(e+j*N);}
S.sort((a,b)=>abs(a)<abs(b)?-1:1);
const hits=[],seen=new Set;let ct=0,vt=0;
for(const e of S){
 ct++;let [,v]=clock(e,M),w=m(8n*J*v*v+K,M),d=0;if(!w)continue;while(w%2n===0n){d++;w/=2n;}
 if(d<21||d%3!==0||m(w*P,8n)!==1n)continue;vt++;
 for(let j=0;j<2;j++){const i=c[Number(m(e,3580n))][j];if(i!==null && i<=d/3-4&&!seen.has(j)){hits.push([String(e),d/3,i,j,ct,vt]);seen.add(j);}}
 if(seen.size===2)break;
}

if(JSON.stringify(out)!=="[[0,3572,435,450,10],[1,3567,435,450,10],[2,3572,435,450,10],[3,3567,435,450,10]]")throw Error("phase counts");
if(JSON.stringify(hits)!=='[["585492760867265557",7,3,1,9688,1381],["-941594800024453736",7,0,0,15580,2224]]')throw Error("least witnesses");
const p=8975n;
function inv(a){let j=1n;while(m(a*j,p)!==1n)j++;return j;}
for(const [raw,k,i,j] of hits){
  const [,v]=clock(BigInt(raw),p), B=m((8n*J*v*v+K)*inv(P),p);let Z=m(9n*B*inv(64n),p);
  for(let h=0;h<i;h++)Z=m(Z*9n*inv(8n),p);
  const sig=j?-1n:1n;
  if(m(64n*Z-39n*sig,p)||m(729n*inv(16n)*Z-19n*sig,p))throw Error("raw moduli");
}
```

The [lifted Wilson quotient](https://github.com/eliottcassidy2000/math/blob/36bcab2cb43954e8803bd170b9a3ddbdd5368340/01-canon/theorems/THM-4651-giuga-sum-at-p-squared-is-the-wilson-quotient-and-the-korselt-giuga-parity-divide.md) is the useful analogy for separating 5 from 25. The [raw-label phase fence](https://github.com/eliottcassidy2000/abstract-structures/blob/0dbd7a8fd7653b925bff0e0967c2816abe33df6a/concepts/guarded-computation/collatz-raw-square-sum-phase-fence-and-aliquot-test.md) keeps the sign and actual addresses, and [Wallis–Pochhammer weights](https://github.com/eliottcassidy2000/math/blob/ac1292e697bbc45030b757821c31456e60733068/04-computation/pochhammer_merge_s196.py) motivate separating the first window from the recurring period. None of these comparisons prove Collatz descent.

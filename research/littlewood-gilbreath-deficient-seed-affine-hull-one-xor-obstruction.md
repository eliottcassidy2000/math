# One combined parity check cannot bypass the three raw Gilbreath marks

At the [99,991 reserve checkpoint](https://github.com/eliottcassidy2000/math/blob/db51cd5b8bac18d8b2385eb51928a42b1678b0c5/research/littlewood-gilbreath-reserve-exact-deficient-seed-count.md), after 71 certified appends, the next reserve needs 39 ones. [Fermat's three actual parity marks](https://github.com/eliottcassidy2000/math/blob/02edcb6ae20fb4a1cb3d903a0ee2c3ed97aad66f/research/gilbreath-deficient-reserve-three-mark-prime-certificate.md) attain that certificate, and no two individual raw sites suffice. A natural alternate read is XOR of arbitrarily many raw sites in one report. **No single XOR of that kind can certify this checkpoint**: the affine span of its 694,165,504 deficient words is the entire 71-dimensional compatible space. Even the words of reserve exactly 36 already have affine rank 70 and their affine span contains the actual word. Two arbitrary combined queries remain undecided here.

## Affine hull decoder

In the existing cost-polynomial fold replace each coefficient by the affine hull over F₂ of the configurations at that exact cost. Evaluate words after XOR with the actual seed, so the actual word becomes 0. Store each nonempty affine hull as an offset o and a row-echelon binary basis U. A sum (alternative configurations) sends two hulls to

    (o₁, span(U₁ ∪ U₂ ∪ {o₁ XOR o₂})).

A product (disjoint lane choices) convolves the cost degrees and combines entries with offset o₁ XOR o₂ and basis span(U₁ ∪ U₂). It is exact: the Cartesian sets' difference spans are the sum of the two individual difference spans. Keep costs only below 39; all contribute nonnegatively. The fold does not enumerate deficient words. One linear parity agreeing with the actual word could exclude all deficient words only if its value on every translated deficient word were 1. That would put the bad affine hull in an affine hyperplane not containing 0, a contradiction. This logic is the same behind parity readouts of the tournament register: a one-bit check can separate an affine obstruction only when the marked point is outside the obstruction's affine hull.

## Reproducible exact check

Use the genuine gap parity at the start and after the 71 appends. Zero-initialize the first 71 bits of the particular inverse and invert the remaining lower-triangular Pascal recurrence. Their XOR with the actual tape is periodic in 128 lanes, and the actual 162-site tape has 62 ones.

```js
const P = 128, L = 162, k = 71, K = 39;
const p = [], sieve = new Uint8Array(101000);
for (let n=2;n<sieve.length;n++) if (!sieve[n]) {
  p.push(n); for(let j=n*n;j<sieve.length;j+=n) sieve[j]=1;
}
function read(m,j) {
  let v=0; for(let i=j;;i=(i-1)&j){
    v^=((p[m-i]-p[m-i-1])/2)&1; if(!i)return v;
  }
}
const z = new Uint8Array(L), y = new Uint8Array(L);
for (let i=0;i<L;i++) {
  y[i]=read(p.indexOf(100853),9499+i);
  if(i<k)continue;
  z[i]=read(p.indexOf(99991),9428+i);
  for(let t=k;t;t=(t-1)&k)z[i]^=z[i-t];
}
const w = Array.from({length:P},()=>[0,0]);
for(let i=0;i<L;i++) w[i%P][1^z[i]]++;
function insert(B,x) {
  while(x){const j=x.toString(2).length-1;
    if(B[j])x^=B[j];else{B[j]=x;return;}
  }
}
function join(a,b,alternatives) {
  if(!a || !b) return alternatives ? (a || b) : null;
  const B=a.B.slice();b.B.forEach(x=>insert(B,x));
  if(alternatives)insert(B,a.o^b.o);
  return {o:alternatives?a.o:a.o^b.o,B};
}
const plus=(a,b)=>a.map((x,i)=>join(x,b[i],true));
function times(a,b){
  const c=Array(K).fill(null);
  for(let i=0;i<K;i++)if(a[i])for(let j=0;j<K-i;j++)if(b[j])
    c[i+j]=join(c[i+j],join(a[i],b[j],false),true);
  return c;
}
function mono(d,o){const a=Array(K).fill(null);if(d<K)a[d]={o,B:[]};return a;}
let a=w.map(([u,v],i)=>{
  const h=y[i]^z[i];
  return [mono(u,BigInt(h)<<BigInt(i)),mono(v,BigInt(h^1)<<BigInt(i))];
}),r=k;
while(r && r<a.length){
  const n=a.length/2;
  a=a.slice(0,n).map(([F,G],i)=>{
    const [H,J]=a[n+i];
    return r<n?[times(F,H),times(G,J)]
      :[plus(times(F,H),times(G,J)),plus(times(F,J),times(G,H))];
  });
  if(r>=n)r-=n;
}
let all=mono(0,0n);
for(const [F,G] of a)all=times(all,r?plus(F,G):F);
function info({o,B}) {
  const C=B.slice();insert(C,o);
  return [B.filter(Boolean).length,C.filter(Boolean).length===B.filter(Boolean).length];
}
console.log(all.flatMap((x,i)=>x?[[i,...info(x)]]:[]));
console.log(info(all.reduce((a,b)=>join(a,b,true),null)));
// [cost, dimension, contains actual]:
// [33,17,false], [34,48,false], [35,62,false],
// [36,70,true], [37,70,false], [38,70,true]
// [71,true] pooled.
```

The result concerns a finite binary relaxation on actual prime data, not a prime-gap or forward Gilbreath bound. An arbitrary XOR is treated as one abstract report, which is more powerful than one physical prime-residue reading.

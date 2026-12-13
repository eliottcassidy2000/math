# Which height changes reopen a protected Gilbreath cone?

**Proved for the named 45-site cap-three comparison.** With site 9 held at literal 1, [the four single-parity blockers](https://github.com/eliottcassidy2000/abstract-structures/commit/1061cdc2647de784aa80d0250e888b23165c1a14) are permanent only while the caps are exact. A cap promotion means allowing one original cap-2 site to use height 3. The minimum joint costs are:

| Additional protected sites | Least promotions that permit a hot apex | Fewest parity changes at that budget |
|---|---:|---:|
| none | 0 | 8 |
| 39 only, or 41 only | 1 | 3 |
| 32 only, or 40 only | 2 | 4 |
| all four | 4 | 6 |
| both early sites 1 and 3 | 1 | 3 |

Above each displayed minimum promotion budget, the parity cost stays constant, except in the first row: one promotion already lowers 8 to 3. Allowing all 21 candidate sites to promote does not improve any of these positive-budget distances. With 39 or 41 protected, the only usable single promotion is **site 37**. Without another protected site, it is the only single promotion attaining the three-change distance. The same one promotion reopens the early two-extra-pin guard. No change is allowed to the prefix caps or to the protected parities.

## The general cost identity

Read the [weighted Pascal fold](https://github.com/eliottcassidy2000/math/commit/b9605fe81efed0dd91fd434e9a61fa6a5d9a6195) and the [cap-three interval polynomial](https://github.com/eliottcassidy2000/math/commit/9a52b512f075feb833733ab4338f4708ae21315d) as one optimization. For a fixed parity word, first substitute the forced extreme marks on the cap-0/1 prefix; they are fixed by parity. On the suffix, original caps are all 2 or 3. The nonextreme mark 0 can always be realized without paying; the extreme mark 1 costs one promotion exactly on an odd cap-2 site, and otherwise zero.

Let F be the projected multilinear polynomial for the apex high bit. **The least promotion cost making F equal to one is the least total weight of a monomial with odd coefficient in F.** For necessity, an accepting assignment contains some present monomial. For sufficiency, choose any such monomial M, set all variables outside M to zero, and sum the values on every subset of M in F2: the sum is the coefficient of M, which is one. Thus some assignment of cost at most the weight of M accepts. This argument makes cancellation harmless after identical projected monomials are combined. It also applies to arbitrary nonnegative prices on the suffix marks. In this cone literal 1 forbids any height-three apex, so a high bit of one is an apex of two.

For band length a greater than the prefix width, every surviving window ends in the suffix. Distinct windows retain distinct last variables and cannot cancel. The price of a window is therefore additive over the odd cap-2 sites it contains. Track a short array of least parity costs at each exact promotion budget instead of a single scalar; alternatives take componentwise minimum, independent subrecords combine by min-plus convolution. The principal Pascal recursion does not change. For a budget B, each window takes O(n(B+1)^2) scalar operations. For short bands, enumerate the prefix's 1,024 Newton words and use the same cost identity on each explicitly projected polynomial. When all parities vanish, the possible constant from the top row cancels (depth 44 has an even number of Lucas terms).

## Witnesses and complete replay

Reference parity: `010110000100010001000100110011111000100110010`; original cap row: `0,1,0,1,1,0,0,0,0,1,2,2,2,3,2,2,2,3,2,2,2,3,2,2,3,3,2,2,3,3,3,3,3,2,2,2,3,2,2,3,3,2,2,3,2`.
Each listed word is checked by the ordinary integer absolute-difference iteration; promotions are exactly its entries 3 at original cap-2 sites. Sites are zero-based.

- Protected `9`: flip `32,37,40`; promote `37`; witness `010110000120030003000300330033330000330300030`.
- Protected `9,32`: flip `1,4,41,44`; promote `41,44`; witness `000100000100030003000300330033333000300333033`.
- Protected `9,40`: flip `1,4,41,44`; promote `41,44`; witness `000100000100030003000300330033333000300333033`.
- Protected `9,32,39,40,41`: flip `4,10,34,37,38,44`; promote `34,37,38,44`; witness `010100000112030003000300330033333030333330033`.

To test a named allowed promotion site, replace the weight of any other odd cap-2 site by B+1. The replay compares every budget through all 21 original cap-2 sites, not just the first feasible budget; a positive-budget price uses actual raised entries, so authorizing an unused promotion is never required.

```js
const p="010110000100010001000100110011111000100110010",box=[0,1,0,1,1,0,0,0,0,1,2,2,2,3,2,2,2,3,2,2,2,3,2,2,3,3,2,2,3,3,3,3,3,2,2,2,3,2,2,3,3,2,2,3,2];
function frontier(pin,B=9){
 const n=p.length, P=2**Math.ceil(Math.log2(n)), inf=Infinity;
 const val=(a=inf,k=0)=>Array.from({length:B+1},(_,i)=>i===k?a:inf);
 const add=(a,b)=>a.map((x,i)=>Math.min(x,b[i]));
 const mul=(a,b)=>a.map((_,i)=>{let z=inf;for(let j=0;j<=i;j++)z=Math.min(z,a[j]+b[i-j]);return z;});
 function tr(C,h){
  const P=C.length;if(h===0||h===P)return C.reduce((s,t)=>mul(s,h===0?t[0]:add(...t)),val(0));
  const q=P/2,A=[];for(let i=0;i<q;i++){const [a,b]=[C[i],C[i+q]];
   A.push([0,1].map(z=>h<=q?mul(a[z],b[z]):add(mul(a[0],b[z]),mul(a[1],b[1^z]))));}
  return tr(A,h<=q?h:h-q);
 }
 let d=val(), rows=Array.from({length:B+1},()=>[]);
 function take(t,key){for(let i=0;i<=B;i++)if(Number.isFinite(t[i])&&t[i]<=d[i]){if(t[i]<d[i])rows[i]=[];d[i]=t[i];rows[i].push(key);}}
 const weight=(i,z)=>0+(box[i]===2&&z===1);
 const forbidden=(i,z)=>i<n&&(z>box[i]||(pin.includes(i)&&z!==+p[i]));
 for(let a=11;a<=n;a++)for(let j=0;j<=n-a;j++)if((j&(n-a))===j){
  const C=Array.from({length:P},(_,i)=>[0,1].map(b=>{
   if(i>=n)return val(0);const z=b^+((i&(a-1))===a-1);
   if(forbidden(i,z)||(j<=i&&i<j+a&&i<10&&z===1))return val();
   return val(+(z!==+p[i]),j<=i&&i<j+a?weight(i,z):0);
  }));
  take(tr(C,a-1),[a,j]);
 }
 for(let x=0;x<1024;x++){
  const bits=Array.from({length:n},(_,i)=>{let z=0;for(let j=i;;j=(j-1)&i){if(j<10)z^=x>>j&1;if(!j)break;}return z;});
  if(bits.some((z,i)=>forbidden(i,z)))continue;
  const a=x?32-Math.clz32(x):1, F=new Set();
  for(let j=0;j<=n-a;j++)if((j&(n-a))===j){
   let m=0n;for(let i=j;i<j+a;i++){if(i<10&&bits[i]){m=null;break;}if(i>=10)m|=1n<<BigInt(i);}
   if(m!==null){if(F.has(m))F.delete(m);else F.add(m);}
  }
  const distance=bits.reduce((s,z,i)=>s+(z!==+p[i]),0);
  for(const m of F){let k=0;for(let i=10;i<n;i++)if(m>>BigInt(i)&1n)k+=weight(i,bits[i]); if(k<=B)take(val(distance,k),[a,'short',x,m.toString()]);}
 }
 for(let k=1;k<=B;k++)if(d[k-1]<d[k]){d[k]=d[k-1];rows[k]=rows[k-1];}
 return {d,rows};
}
for(const f of [[9],[9,32],[9,39],[9,40],[9,41],[9,32,39,40,41],[9,1,3],[9,43]])
  console.log(f,frontier(f,21).d);
```

This couples the parity and actual-height obstructions at one named cut. It does not show that prime gaps reach such a cap box, or that the original Gilbreath conjecture holds.

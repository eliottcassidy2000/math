# Exact universal binary divisor for equal blocks of size 2 modulo 4

Let F_T be the indexed forced-forward read with m equal blocks of size b, and R=(F_T-F_transitive)/(2m!). Write s(n) for binary popcount. For every b>=6 with b=2 mod 4 and every m>=1 the minimum of v2(R) over tournaments (v2(0)=infinity) is exactly

```
2m-1 + min_{0 <= u < m, 0 <= o <= m-u} [(s(b)-3)u + s(u) - s(bu+o)].
```

This extends the [odd-size exact divisor and even-size asymptotic bounds](https://github.com/eliottcassidy2000/math/commit/0c4c22a41b42fb9b726b49020087e204e5685d23). It gives the normalized divisor; raw precision adds 1+v2(m!). The same expression gives a lower bound for all even sizes, but sharpness below uses that b/2 is odd. For example b=2 has no odd cycles, so every R is zero and it is excluded.

## Lower bound: componentwise monotonicity of carries

As in the [cycle expansion and completion formula](https://github.com/eliottcassidy2000/math/commit/7365d3d81cbed30e2e807c8b03efb1f62989cfb7), first select a collection of k disjoint odd directed cycles, and then partition the selected cycles into t nonempty occupied blocks. Put u=m-t and let o be the number of occupied blocks with an odd number of marked cycles. Since b is even, these are precisely the groups with odd deficit, so k>=2t-o.

The completion count of a grouping is Q_b(u) multiplied by the multinomial with inputs ub and the t deficits. For the purpose of lower-bounding that multinomial valuation, replace every odd deficit by 1 and every even deficit by 0. This just erases input bits. In multinary addition in base two, an incoming carry of c and column sum a produce outgoing carry floor((a+c)/2), so erasing any input bits cannot increase the carry at any column. The sum of outgoing carries is the multinomial valuation: subtract the output bit from the input column sum and telescope. Thus the exact carry cost of the simplified inputs, s(ub)+o-s(ub+o), is a lower bound on the real one.

The normalized contribution includes 2^(k-1). Legendre gives v2(Q_b(u))=(s(b)-1)u+s(u)-s(bu). Adding the three costs gives the displayed lower bound for each grouping, hence for every packing-type coefficient and every tournament.

## Sharpness: a maximum-occupancy minimizer protects one type

Among minimizers (u,o), take one with largest t=m-u. Use the type consisting of o cycles of length b-1, and 2(t-o) of length b/2. All of these are odd. Each long cycle must sit alone. Two half-length cycles fill a block; three do not fit. The fewest occupied blocks possible is consequently exactly t.

At this occupancy the number of groupings is the number (2(t-o)-1)!! of matchings of the half-length cycles, an odd number (also 1 if none). Every such grouping has k=2t-o and deficits consisting of o ones and t-o zeros. They all contribute the same completion count, and that count times 2^(k-1) has valuation exactly the bound. Any other grouping splits at least one pair, using strictly more than t occupied blocks. It must have *strictly larger* valuation, by the maximum-occupancy choice among all minimizers. The normalized coefficient of this one packing type therefore attains the bound.

Finally, [the path-forest independence argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797065996393059) prevents cancellation between types on all tournaments. In Boolean edge-orientation variables the polynomial of an odd cycle cancels in highest degree against its reverse. Its next degree consists of the paths formed by omitting a single edge. For disjoint cycles the corresponding leading monomial is a forest of disjoint paths, and closing the components recovers the unique underlying cycle packing. Compare maximum degree to see that any nonzero binary linear combination of types gives a nonzero multilinear polynomial, which does not vanish on the full Boolean cube. Apply this after dividing the coefficients by their common minimal power of two.

## Replay

The first loop uses exact summed factorial coefficients for the constructed type, including every way to split its paired half-cycles. The second independently enumerates every type and every valid grouping for nine smaller boards. Output: 315 witness cases and 998 brute-force types.

```js

const pc=n=>{let v=0;for(;n;n&=n-1)v++;return v};
function minimum(b,m){
 let best=Infinity, arg;
 for(let t=1;t<=m;t++)for(let o=0;o<=t;o++){
   const u=m-t, z=2*m-1+(pc(b)-3)*u+pc(u)-pc(b*u+o);
   if(z<=best){best=z;arg=[t,o];}
 }
 return [best,...arg];
}
const f=[1n]; for(let n=1;n<=512;n++)f.push(f.at(-1)*BigInt(n));
const v=n=>{let q=0;for(;n%2n===0n;n/=2n)q++;return q};
function coefficient(b,m,k,D) {
 const u=m-D.length, n=D.reduce((s,d)=>s+d,u*b);
 return (2n**BigInt(k-1))*f[n]/(f[b]**BigInt(u)*f[u]*D.reduce((p,d)=>p*f[d],1n));
}
let tested=0;
for(let b=6;b<=62;b+=4)for(let m=1;m<=Math.min(55,Math.floor(512/b));m++){
 const [val,t,o]=minimum(b,m), e=t-o,k=o+2*e;
 let W=0n;
 for(let j=0;j<=Math.min(e,m-t);j++){
  const ways=f[2*e]/(f[2*j]*2n**BigInt(e-j)*f[e-j]);
  W+=ways*coefficient(b,m,k,[...Array(o).fill(1),...Array(e-j).fill(0),...Array(2*j).fill(b/2)]);
 }
 if(v(W)!==val)throw Error(JSON.stringify({b,m,val,got:v(W)}));
 tested++;
}
let brute=0;
for(const [b,m] of [[6,1],[6,2],[6,3],[6,4],[6,5],[10,2],[10,3],[14,2],[18,2]]){
 let best=Infinity;
 function types(L,lo,left){
  if(L.length){
   let W=0n;
   function group(i,D){
    if(i===L.length){W+=coefficient(b,m,L.length,D);return;}
    for(let j=0;j<D.length;j++)if(D[j]>=L[i]){
     D[j]-=L[i];group(i+1,D);D[j]+=L[i];
    }
    if(D.length<m){D.push(b-L[i]);group(i+1,D);D.pop();}
   }
   group(0,[]);
   if(W)best=Math.min(best,v(W));
   brute++;
  }
  for(let l=lo;l<b&&l<=left;l+=2)types([...L,l],l,left-l);
 }
 types([],3,b*m);
 if(best!==minimum(b,m)[0])throw Error(JSON.stringify({b,m,best}));
}
console.log({tested,brute});

```

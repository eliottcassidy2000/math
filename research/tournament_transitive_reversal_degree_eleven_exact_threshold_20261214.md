# Exactly 49 old vertices first delay transitive reversal to degree eleven

This extends the [contact-polynomial dictionary and degree-3 through degree-9 thresholds](https://github.com/eliottcassidy2000/math/commit/d1defdd6be304440a1a63c6b2ff16e60a74e87b6), in the same model: reverse the old transitive tournament without changing the newcomer's labeled binary contacts. The least old order for first detection at degree 11 is **49** (least even old order **50**). Each minimum has just one nonzero mirror-difference vector up to sign.

For contact bits x_i, let a_i=x_i−x_(n−1−i) and P(q)=Σ_i a_i q^i. The reciprocal characteristic difference is z²P(1+z). Writing d_i=n−1−2i for the left-half pairs, four odd-moment constraints Σ_i a_i d_i^j=0 for j=1,3,5,7 are equivalent to vanishing through order eight at 1. The order-nine derivative then decides exact degree 11. Padding an equal contact at both ends replaces P by qP, so it suffices to exclude n=47 and n=48 to certify the two parity minima. This uses actual fixed contacts, not just a formal spectrum with arbitrary real coefficients.

| Old order | Left mirror differences (+, −, 0) | Coefficient of z^11 | Contact words, including sign reversal |
|---:|:---|---:|---:|
| 49 | `+--00+0++-0--+-00000++0+` | −498960 | 4096 |
| 50 | `+--00++-+000-0--+00+-+++0` | −582120 | 1024 |

The displayed sign gives the displayed coefficient; the other sign negates it. The zero entries in the word of differences permit either common contact bit, and at odd order the center is separately free. The two nonzero choices at each minimum are the opposite signs of the displayed vector.

Using the [path-gap evaluation](https://github.com/eliottcassidy2000/math/commit/ab8620f77427970622e6f0c05aeeb870aaa6ba4a), every completion at old order 49 has absolute Hamiltonian-path gap 81725062396006. For the completion with every free bit zero and the displayed sign, the exact path counts are 183099540060119 and 101374477664113. These agree in every reciprocal spectral coefficient through degree ten. The same completion at old order 50 has absolute path gap 164747348004646. This is an exact finite threshold in the transitive family, not a lower bound for general old tournaments.

## Exhaustive four-moment replay

The four upper-left tuple maps are injective in the stated checks (the script verifies that rather than assuming it). Opposite-key matches include the zero word. Match counts are 1,1,3,3 at old orders 47,48,49,50. Checking the order-nine coefficient exactly separates the two nonzero matches from the zero word. Every moment in the search is integral and bounded by 25·49^7 < 2^53; final binomial coefficients and path totals use BigInt.

```js
const bin=(n,k)=>{if(k>n)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a;};
function run(n){
 const m=n>>1,h=m>>1,dim=4;
 const W=Array.from({length:m},(_,i)=>Array.from({length:dim},(_,j)=>(n-1-2*i)**(2*j+1)));
 const p=Array(dim).fill(0),tr=Array.from({length:m+1},(_,i)=>3**i),L=new Map(),out=[];
 function en(lo,hi,f){
  function rec(i,code){
   if(i===hi){f(code);return;}
   for(let j=0;j<dim;j++)p[j]-=W[i][j];
   rec(i+1,code);
   for(let j=0;j<dim;j++)p[j]+=W[i][j];
   rec(i+1,code+tr[i-lo]);
   for(let j=0;j<dim;j++)p[j]+=W[i][j];
   rec(i+1,code+2*tr[i-lo]);
   for(let j=0;j<dim;j++)p[j]-=W[i][j];
  }
  rec(lo,0);
 }
 function coeffs(a,b){
  let w=Array(n).fill(0);
  for(let i=0;i<m;i++){
   let u=i<h?a:b;
   w[i]=u%3-1;w[n-1-i]=-w[i];
   if(i<h)a=Math.floor(a/3);else b=Math.floor(b/3);
  }
  return w;
 }
 en(0,h,a=>{const k=p.join(",");if(L.has(k))throw Error("noninjective");L.set(k,a);});
 en(h,m,b=>{const a=L.get(p.map(x=>-x).join(","));if(a===undefined)return;
  const w=coeffs(a,b),cf=j=>w.reduce((s,x,i)=>s+BigInt(x)*bin(i,j),0n);
  for(let j=0;j<9;j++)if(cf(j))throw Error("early term");
  out.push([w.slice(0,m).join(","),String(cf(9))]);
 });
 return out;
}
for(let n of [47,48,49,50])console.log(n,run(n));
```

The [unsigned-to-anchored tournament atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/4df4a4028ba0832d61b271d404db0d036d2d88d4) has a different forgetting map: keeping all labeled unsigned cycle flags preserves induced path counts, whereas truncating the ordinary spectrum can miss the roughly 81-trillion gap here.

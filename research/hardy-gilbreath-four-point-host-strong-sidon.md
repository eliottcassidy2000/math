# Universal four-point Gilbreath hosts are strong Sidon rulers

The [quadratic-exponent construction](https://github.com/eliottcassidy2000/math/blob/2fde2d82f8b2444d2f09f3a7cdedc16be7f23c27/research/nemenyi-gilbreath-four-prime-near-quadratic-parabola-host.md) sets a clean lower-bound problem. Strengthen the older [restricted pair-sum argument](https://github.com/eliottcassidy2000/math/blob/73dec3530061e54df224f8a3bf3da9e1c79046e3/research/littlewood-gilbreath-polynomial-span-divisibility-hosts.md) by keeping the *first folded row*. Every such host with at least four points has all positive pair differences distinct, including differences with a shared endpoint.

For four ordered points write their consecutive gaps as a,b,c. Their six pair distances are a,b,c,a+b,b+c,a+b+c, and their first folded gap row is |b−a|, |c−b|. An equality between distinct pair distances not excluded by positivity must be one of:

- equality of two of a,b,c;
- a=b+c, giving |b−a|=c;
- c=a+b, giving |c−b|=a;
- a+b=b+c, giving a=c.

Each is therefore rejected already by the top two gap rows. Two equal distances supported on three host points can be embedded in any fourth point, so no three-term progression escapes by sharing a vertex. This direction is not reversible: the Golomb ruler (0,1,4,6) has six distinct pair distances, but its gap board starts (1,3,2), (2,1). This is the structural difference between a Sidon support and the extra named folds.

## Width in the original prime-shift units

Normalize a residue class mod 2Q by writing its sorted points x₁<⋯<x_k on the integer lattice, and put N=x_k−x₁. For any 1≤t<k, the
`m=tk−t(t+1)/2`
positive differences x_(i+j)−x_i for 1≤j≤t are distinct. Their sum is at least m(m+1)/2. For each j it is also a telescoping difference between the last and first j positions, at most jN. Thus

`N ≥ m(m+1)/(t(t+1)).`

Taking t=floor(√k) gives N≥k²−O(k^(3/2)). In the original shift units the resulting bound is (2Q)k²−O(Qk^(3/2)), rather than the earlier restricted pair-sum lower bound with leading constant Q/2. For a universal r-point host, r≥4 fixed, reserve the largest r−4 points, so that every four points of the remaining k=K−r+4 form the first four positions of a checked board. Both upper rows used above are still present. This improves the necessary span of the host; it says nothing about the leading prime-2 wall, Cramér-scale gaps, or the minimum span of a single consecutive-prime realization.

## Finite replay

Minimum normalized integer spans for universal four-point tests on k=4,5,6,7 marks are **11,17,28,43**, respectively. Up to reflection the numbers of minimizers are **4,3,2,3**. These are unfiltered integer rulers, not necessarily admissible after rescaling. The following enumerates every possibility after the proved positive-difference filter. Positive-difference count gives the starting bound, and reflection discards only a reversed copy (a symmetric ruler of length at least four cannot pass the difference filter).

~~~js
function good4(a,b,c) {
 const d=Math.abs(b-a),e=Math.abs(c-b);
 const u=[a,b,c,d,e,Math.abs(e-d)];
 return !u.includes(0)&&new Set(u).size===6;
}
function solutions(k,H) {
 const a=[0], used=new Uint8Array(H+1), out=[];
 function rec() {
  if(a.length===k){
   if(a[1]<=H-a.at(-2))out.push(a.slice());
   return;
  }
  let lo=a.at(-1)+1,hi=H-(k-a.length-1);
  if(a.length===k-1)lo=hi=H;
  for(let n=lo;n<=hi;n++){
   if(a.some(x=>used[n-x]))continue;
   let ok=true;
   for(let i=0;i<a.length&&ok;i++)for(let j=i+1;j<a.length&&ok;j++)
    for(let s=j+1;s<a.length;s++)
     if(!good4(a[j]-a[i],a[s]-a[j],n-a[s])){ok=false;break;}
   if(!ok)continue;
   for(let x of a)used[n-x]=1;
   a.push(n);rec();a.pop();
   for(let x of a)used[n-x]=0;
  }
 }
 rec();return out;
}
for(let k=4;k<=7;k++)for(let H=k*(k-1)/2;;H++){
 const out=solutions(k,H);if(out.length){console.log(k,H,out);break;}
}
~~~

Direct replay also checked all 12,650 four-subsets of [0,24], with 4,114 good boards and no repeated positive difference among them. Separately I independently trial-divided all 15 prime shifts in Neményi's larger fixture and recomputed all 1,365 boards; all passed, and the span of that prime-shift fixture is 1,174,214,736. Again, these 15 primes are not claimed to be consecutive.

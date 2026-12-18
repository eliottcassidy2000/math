# Fixed Rule 30 lower bounds for five through eight wrong reports

The [antipodal Krawtchouk certificates for three and four lies](https://github.com/eliottcassidy2000/math/blob/61593bd3a96ce67228efb9b85da4781fc78353d0/research/rule30-antipodal-delsarte-three-and-four-lie-bounds.md) extend to the next four fault budgets. For t=5,6,7,8 the respective fixed lower bounds are **38,42,47,51** reads. The ordinary sphere-packing thresholds are 36,39,42,46 respectively. These new bounds use only antipodality, so they need neither the zero-correlation clique census nor any assumption that the offsets are distinct. They also apply to the corresponding mixed budgets whenever 2t'+e'+1 reaches the displayed distance.

Each certificate is a nonnegative weighted sum P of even Krawtchouk degrees. Let M=max P(i) over d≤i≤n−d. Antipodality, size 2^17, and distance d require 0≤Σ A_i P(i)≤2P(0)+(2^17−2)M. The following direct BigInt replay shows strict negativity at the excluded length for each t. Smaller lengths extend by appending probes without reducing distance; the result is a lower bound and not a construction at the next length.

```js
const rows=[[5,37,11,[[2,60563380],[4,13802817],[6,1408451],[32,1408451],[34,13802817],[36,60563380]]],[6,41,13,[[2,34453782],[4,6197479],[6,525210],[36,525210],[38,6197479],[40,34453782]]],[7,46,15,[[2,37630385],[4,6190476],[6,510204],[42,850340],[44,9410431],[46,84183673]]],[8,50,17,[[2,26313962],[4,3681408],[6,260477],[46,434128],[48,5672609],[50,53889789]]]];
function C(n,k){
 if(k<0||k>n)return 0n;
 let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n+1-i)/BigInt(i);
 return r;
}
function K(n,j,i){
 let r=0n;for(let h=0;h<=j;h++)
   r+=(h%2?-1n:1n)*C(i,h)*C(n-i,j-h);
 return r;
}
for(const [t,n,d,W] of rows){
 const P=i=>W.reduce((a,[j,w])=>a+BigInt(w)*K(n,j,i),0n);
 let M=P(d);
 for(let i=d;i<=n-d;i++)if(P(i)>M)M=P(i);
 if(W.some(([j,w])=>j%2||w<0)||M>=0n||2n*P(0)+131070n*M>=0n)
  throw Error('invalid certificate '+t);
}
```
A floating-point linear program selected the weights; the BigInt check, not the optimizer, proves the bounds.

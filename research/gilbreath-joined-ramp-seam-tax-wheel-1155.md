# A four-label cost that appears only when the two ramps are joined

In the [signed sharp-tent wheel model](https://github.com/eliottcassidy2000/math/blob/7ad5fd0dbbc31c1cb1fc41ad43a5cf1553ba009c/research/gilbreath_seven_prime_hitting_set_one_defect_robustness.md), separate ramp minima can underestimate the full cost even after both are conditioned on the exact number of shared bad labels. For P=3·5·7·11=1155, at the **prime width parameter q=149** the conditioned independent calculation gives 12, but the exact joined minimum is **16**. At q=78 the corresponding values are 4 and **8**. These are exact wheel statements, not assertions of prime attainability; for actual labels the normalization requires the scale to be a unit modulo P.

Let b(t) be 1 on nonunits, 0 on units. For ascending half endpoints (v,t), let f_h(v,t) be the minimum bad-label count after signed increments ±1,…,±h from the two equal initial gaps, including the entering three labels. The update is
```
f₀(v,t) = b(t)+b(t−2v)+b(t−4v),
f_h(v,t) = b(t)+min(f_(h−1)(v−h,t−2v), f_(h−1)(v+h,t−2v)).
```
All addresses are residues mod P. Reverse the descending half and negate its labels to get another rising half; the shared gap v then forces its terminal label to be 2v−t. Put j=b(t)+b(t−2v). Exact joining has cost f_q(v,t)+f_q(v,2v−t)−j. Both terms include the same two physical seam labels, hence the subtraction. The two signs on the halves are otherwise independent, so minimizing this formula is exact. In contrast, even the better separate-ramp lower bound 2 min_{v,t: seam count j} f_q(v,t)−j can join incompatible endpoints.

| q | One-side minimum, for j=0,1,2 | Independent cost by j | Exact joined cost by j |
|---|---|---|---|
| 78 | 2,3,4 | 4,5,6 | **8,8,9** |
| 149 | 6,7,8 | 12,13,14 | **16,17,17** |

At 149 there are only two unit-seam states attaining the separate one-side minimum of 6; none gives a matched pair of cost 12. A clean-seam minimizer of the exact joint calculation is (v,t)=(65,29), where the partner label is 101 and both sides cost 8. A one-miss-seam minimizer costs 11+7−1=17. Thus the new information is not another independent disjoint interval quota; it comes from the physical identification of the two endpoint addresses. The next test is to carry endpoint-conditioned costs on short terminal windows and pack preceding windows on disjoint label intervals, instead of dropping phase information at the interface.

Both a separate exact-cost bitset calculation and the scalar dynamic program below give the displayed minima. The scalar replay requires no sign-symmetry shortcut.
```js
function scalar(ps,Q){
 const P=ps.reduce((a,b)=>a*b),N=P*P,A=Uint16Array.from({length:P},(_,t)=>+ps.some(p=>t%p===0));let f=new Uint16Array(N),g=f.slice();
 for(let v=0;v<P;v++)for(let t=0;t<P;t++)f[v*P+t]=A[t]+A[(t-2*v+2*P)%P]+A[(t-4*v+4*P)%P];
 for(let h=1;h<=Q;h++){for(let v=0;v<P;v++){
  const a=((v+h)%P)*P,b=((v-h+Q*P)%P)*P, z=(2*v)%P;
  for(let t=0;t<P;t++){const u=(t-z+P)%P;g[v*P+t]=Math.min(f[a+u],f[b+u])+A[t];}
 }[f,g]=[g,f];}
 let loose=[Infinity,Infinity,Infinity],joint=loose.slice(),arg=loose.slice(),opt=[0,0,0],low=[0,0,0];
 for(let v=0;v<P;v++)for(let t=0;t<P;t++){
  const u=(2*v-t+P)%P,h=A[t]+A[(t-2*v+2*P)%P],i=f[v*P+t],j=f[v*P+u],m=i+j-h;
  if(i<loose[h]){loose[h]=i;low[h]=0;} if(i===loose[h])low[h]++;
  if(m<joint[h]){joint[h]=m;arg[h]=[v,t,i,j];opt[h]=0;}if(m===joint[h])opt[h]++;
 }
 return {loose,joint,arg,opt,low};
}
for(const [q,loose,joint,witness] of [
 [78,[2,3,4],[8,8,9],[0,82,4,4]],
 [149,[6,7,8],[16,17,17],[65,29,8,8]]
]){
 const z=scalar([3,5,7,11],q);
 if(String(z.loose)!==String(loose)||String(z.joint)!==String(joint)||String(z.arg[0])!==String(witness))throw Error(JSON.stringify(z));
}
```

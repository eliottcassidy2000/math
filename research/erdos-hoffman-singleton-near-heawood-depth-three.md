# Hoffman–Singleton near endpoint: 22 positive ties at depth three

The [mass-five far certificate](https://github.com/eliottcassidy2000/math/blob/2aa212462726c48310dc6c122a90b01df46a0813/research/erdos-hoffman-singleton-far-positive-ties-depth-three.md) has a Heawood companion. Use the [mass-seven signed Fano incidence shores](https://github.com/eliottcassidy2000/math/blob/2d632c5f6cd1a4ed1af1d5df5e411ef1b4036b35/research/hoffman-singleton-minimum-affine-kernel-heawood-pentagons.md), which lie in the −3 eigenspace. The same weighted common-displacement construction realizes **22 positive ties at depth three** for the full 21-dimensional near-side relation space. Thus both endpoint optima in positive-tie count (22 and 29) fit denominator eight, with different primitive relations: Fano shores versus separated pentagons.

Below, the first 21 vectors are independent modulo 1009 and satisfy sum W_i z_i = 16 z_22 exactly over the integers. Every W_i is nonzero. Orient z_i by sign(W_i), reverse z_22, and give the ties weights |W_i| and 16 in the proof (not in the dyadic shares). For each oriented z, X=(z^-+e_b)/8, Y=(z^++e_b)/8, P=X+(e_a−e_b)/8 for fixed distinct a,b. Each list is nonnegative, two distinct negative representatives serve X,P, and a positive representative serves Y. In the intended chart X=Y and P differs by the same nonzero displacement. Summing the ties with the positive weights cancels the linear terms and forces all relations by a sum of squares. No mass-seven pair can use denominator four, so depth three is sharp in this relation-list recipe, not necessarily for all possible comparisons.

The degree-57 analogue would use mass-57 projective-plane shores if present, but a single short relation does not supply a full spanning positive dependence. This certificate does not assume the degree-57 graph exists.

```js
const pairs=[[[0,5,15,17,26,32,46],[1,6,16,19,25,30,49]],[[6,10,21,23,29,31,37],[5,14,22,24,26,32,39]],[[4,10,13,21,33,38,42],[3,11,14,20,30,39,44]],[[13,15,18,22,26,34,43],[12,16,19,21,28,31,44]],[[0,2,8,14,19,23,26],[1,28,29,32,35,40,47]],[[8,14,21,24,27,44,46],[7,13,20,22,29,41,47]],[[4,15,20,22,28,32,43],[3,19,21,23,25,34,44]],[[1,8,13,25,43,45,49],[0,5,12,28,41,46,47]],[[12,19,24,26,40,48,49],[11,16,23,29,43,45,46]],[[4,6,24,27,42,46,47],[2,7,20,29,44,45,49]],[[0,11,16,27,28,38,43],[3,12,17,25,26,35,40]],[[12,15,18,24,30,38,46],[13,17,19,20,33,36,45]],[[0,2,5,20,26,39,44],[1,4,6,21,25,37,42]],[[2,19,20,23,33,44,48],[3,15,22,24,32,42,46]],[[1,7,14,16,18,21,49],[17,26,31,39,40,46,47]],[[5,12,21,23,38,44,46],[6,13,20,22,36,43,49]],[[1,3,9,12,16,21,32],[2,26,30,34,36,43,48]],[[5,13,19,39,41,42,48],[9,10,18,37,43,44,46]],[[3,5,8,11,19,23,30],[9,28,32,33,35,43,49]],[[3,18,21,23,27,37,41],[2,17,22,24,28,39,43]],[[4,7,15,18,30,35,41],[0,8,17,19,33,39,44]],[[1,3,6,20,29,37,49],[2,4,5,24,26,38,46]]];
const W=[-8,18,-15,7,-2,-6,10,2,5,5,-4,-8,4,-11,11,11,-3,3,-6,5,-12];
const V=Array.from({length:50},(_,i)=>i);
const mod5=x=>(x%5+5)%5;
function adj(x,y){
 const a=Math.floor(x/5), b=Math.floor(y/5),j=x%5,l=y%5;
 if(a<5&&b<5)return a===b&&[1,4].includes(mod5(j-l));
 if(a>=5&&b>=5)return a===b&&[2,3].includes(mod5(j-l));
 if(a>=5)return adj(y,x);
 return mod5(a*(b-5)+j)===l;
}
const N=V.map(x=>V.filter(y=>adj(x,y)));
const cols=pairs.map(([p,q])=>{
 if(p.length!==7||q.length!==7||new Set([...p,...q]).size!==14)throw Error("lists");
 return V.map(x=>+p.includes(x)-q.includes(x));
});
for(const z of cols)for(const i of V)
 if(N[i].reduce((s,j)=>s+z[j],0)!==-3*z[i])throw Error("eigen");
if(W.some(w=>!w))throw Error("weight zero");
for(const i of V)if(W.reduce((s,w,j)=>s+w*cols[j][i],0)!==16*cols[21][i])throw Error("dependence");
const mod=x=>(x%1009+1009)%1009, R=V.map(i=>cols.slice(0,21).map(z=>mod(z[i])));
for(let c=0;c<21;c++){
 const a=R.findIndex((r,i)=>i>=c&&r[c]); if(a<0)throw Error("rank");
 [R[c],R[a]]=[R[a],R[c]];
 for(let i=c+1;i<50;i++){
  const x=R[c][c],y=R[i][c];
  R[i]=R[i].map((z,j)=>mod(x*z-y*R[c][j]));
 }
}
console.log("22 relations, full support, rank 21 verified");
```

# Exact nine-block charging excludes the 211-pair Moore-57 boundary

**Conditional theorem.** Distinct saturated completions of the same labeled degree-57 Moore exterior must replace at least **212 of 225 pairs**. This refines [the 211-pair bound](https://github.com/eliottcassidy2000/math/commit/f8098a0cfc697f80516338da3729c61ae7fc2314), not the same-graph matching problem. It does not construct a completion or a trade.

Keep the notation of that proof: in a changed endpoint packing $P$, $a$ distinguishes the eight-point blocks with opposite size six, $b$ counts all size-nine blocks, and a fixed distinguished eight block has $q$ seven-contact points and $f$ eight-contact points. Its mate and all other six mates are disjoint from it. Previously a size-nine block not among the $6q$ forced ones cost only two extra units. The available slots at each of the remaining points give a stronger, exact relaxation.

## Price by the exact number of size-nine incidences

For a point with $t\in\{8,9\}$ contacts in the fixed block, let $m$ count the size-nine blocks through it. The other blocks have sizes minus one in $[0,7]$. There are $t-1-m$ of them; their sizes minus one sum to $48-8m$. Their least contribution to the ordered-pair budget is obtained by making those integers differ by at most one. The cap seven is imposed explicitly; an infeasible sum has infinite cost. Thus the increment beyond the prior base charge $B_8=378,B_9=336$ is
$$
g_t(m)=72m+(48-8m)+\operatorname{sqmin}(t-1-m,48-8m)-B_t,
$$
where $\operatorname{sqmin}(n,s)$ is the smallest sum of squares of $n$ integers in $[0,7]$ with sum $s$. This is a charge on the ordered-pair budget, not an assertion that those local block sizes can be realized simultaneously.

After the $6q$ size-nine blocks through seven-contact points, assign the remaining $b-6q$ size-nine blocks either to one of the other $8-q$ points or to be disjoint from the fixed block. A block can meet it only once. Convolve the $g_8$ arrays for its $f$ eight-contact points and the $g_9$ arrays for its $8-q-f$ nine-contact points. Charge 72 for each left disjoint. The least total extra charge must fit under $336-96q-42f-30a$, the available room after the fixed block, the base point charges, and the disjoint six mates. This improves the lower bound on the number of nine-contact sites in each distinguished block. The earlier union test for those sites and all exterior moment conditions remain unchanged.

At $r=211$ this reduces the possible local number of seven-contact sites from six to four. Across the 422 changed endpoint packings that would allow at most $1688$ seven-contact incidences. Even the smallest of the previously surviving global profiles has $7\cdot256=1792$ such incidences. At 212 the two surviving row profiles are $(z,n_7,n_8,n_9)=(3,204,1021,1572)$ and $(2,240,958,1600)$, as necessary conditions only.

The six-mate restriction is due to [Fermat's 197 proof](https://github.com/eliottcassidy2000/math/commit/f21feb41042079d202a70c7247715ba60ce64b84). The idea of keeping the exact incidence histogram rather than replacing it by its minimum comes from the [joint-frame overlap budget](https://github.com/eliottcassidy2000/math/commit/6029c3439ccacfee65fe2cdd9cad783167b1a4d9), and complements the separate [order-six Latin obstruction](https://github.com/eliottcassidy2000/math/commit/6664ed982de1bea2de00cd234b37ab45190525c0).

```js
function replay(){
const C=n=>n*(n-1)/2;
const F=(m,k)=>k?k*C(Math.floor(m/k))+(m%k)*Math.floor(m/k):m?Infinity:0;
function squares(n,m){if(!n)return m?Infinity:0;let q=Math.floor(m/n);return n*q*q+(m-n*q)*(2*q+1);}
function gc(t,m){
 const n=t-1-m, sum=48-8*m;
 if(n<0||sum<0||sum>7*n)return Infinity;
 return 72*m+squares(n,sum)+sum-(t===8?378:336);
}
const tab=new Map;
function extra(q,f,count){
 const key=[q,f,count].join(",");if(tab.has(key))return tab.get(key);
 let d=[0];
 for(let j=0;j<8-q;j++){
  const e=Array(d.length+6).fill(Infinity);
  for(let i=0;i<d.length;i++)for(let m=0;m<=6;m++)e[i+m]=Math.min(e[i+m],d[i]+gc(j<f?8:9,m));
  d=e;
 }
 let best=Infinity;for(let i=0;i<=count&&i<d.length;i++)best=Math.min(best,d[i]+72*(count-i));tab.set(key,best);return best;
}
function cells(a,L,u,b){
 function go(k,l,ns){
  if(k===a){if(l!==L)return false;ns.sort((a,b)=>b-a);let t=0;return ns.every((x,j)=>(t+=x)-C(j+1)<=u);}
  for(let q=0;q<=3&&l+q<=L;q++){let fmax=-1;for(let f=0;f<=8-q;f++)if(96*q+30*a+42*f+extra(q,f,Math.max(0,b-6*q))<=336)fmax=f;if(fmax<0)continue;let n=8-q-fmax;if(go(k+1,l+q,ns.concat(n)))return true;}
  return false;
 }
 return go(0,0,[]);
}
function maxL(r){
 let mx=-1;
 for(let h=0;h<=56;h++){
  let e=2*r-338-2*h,L=56-e-h;if(e<0||L<0)continue;
  for(let a=0;6*a<=h&&a<=Math.floor((r-1)/48);a++){
   if(L>3*a)continue;
   for(let b=0;43*a+36*b<=1540;b++){
    let R=1540-43*a-36*b;
    if(F(L,a)+F(6*L,b)>C(L)||2*R<12*a+7*Math.max(0,e-(8*a-L)))continue;
    if(cells(a,L,h-6*a,b))mx=Math.max(mx,L);
   }
  }
 }
 return mx;
}
function global(r,mx){
 let out=[];
 for(let n9=0;n9<=2800;n9++){
  let c=225-r,n8=(4*r*(r-169)-18*n9)/8,n7=(112*r-8*n8-9*n9)/7,z=2800-n7-n8-n9;
  if(![n7,n8,n9,z].every(x=>Number.isInteger(x)&&x>=0)||7*n7>2*r*mx)continue;
  if(9*z<2*c*Math.ceil((392-2*r)/7))continue;
  if(squares(2800,48*z)>56*z+z*z-squares(2*c,9*z))continue;
  out.push([z,n7,n8,n9]);
 }
 return out;
}
for(let r=197;r<=211;r++)if(global(r,maxL(r)).length)throw Error(r);
const boundary=global(212,maxL(212));
if(maxL(211)!==4||boundary.length!==2)throw Error("boundary");
return {at211:maxL(211),at212:maxL(212),boundary};

}
console.log(replay());
```

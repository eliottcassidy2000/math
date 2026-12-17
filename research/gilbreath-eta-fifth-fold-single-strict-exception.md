# Eta-square has only one strict comparison failure at the fifth fold

Continue [the third and fourth fold census](https://github.com/eliottcassidy2000/math/blob/c277afed5e483313ab836a8f6f71e73730ad59b7/research/gilbreath-eta-third-sign-rigidity-and-two-fourth-fold-exceptions.md). For six consecutive primes all greater than 3 and below 2^64, compare the neighboring ordinary depth-four cells signed right minus left, then compare the corresponding cells of E(p)=(p²−1)/24. Among all strict ordinary comparisons the sole failure is
```
primes             ordinary signed difference   transformed signed difference
13,17,19,23,29,31               +2                            0
```
In particular the fifth fold suffers **no strict sign reversal** in the stated range, even though the fourth fold does. This does not constrain ties or prove the infinite leading-wall conjecture.

Use the [Pascal mass inequality](https://github.com/eliottcassidy2000/math/blob/71bea0b8785305b07ba84812db43db627c803293/research/gilbreath-eta-square-pascal-disjoint-mass-decoder.md) at each depth-four parent, with a common endpoint scale H and full span R for the six-point window. Row three has two largest weights 3 and 3. Therefore each error is at most 3R²/2 in 24-scaled eta units and the comparison error at most 3R². The ordinary nonzero difference has magnitude at least 2, so 2H>3R² protects the sign. With start a, H≥2a and R≤5G by the [exhaustive prime-gap input through 2^64](https://primegap-list-project.github.io/fully-analyzed/) (the gap cap G=1550 is the one used in the linked earlier fold census), it suffices to have a>75G²/4. Below that bound the following direct sieve covers every start, retaining exact integer gap products in the first eta row.

```js
function census(){
const G=1550,T=Math.ceil(75*G*G/4),N=T+5*G+20,M=new Uint8Array(N+1);let A=[],bad=[],tot=0,strict=0;
function a4(a,b,c,d){let x=Math.abs(b-a),y=Math.abs(c-b),z=Math.abs(d-c);return Math.abs(Math.abs(z-y)-Math.abs(y-x));}
for(let p=2;p<=N;p++)if(!M[p]){
 if(p*p<=N)for(let k=p*p;k<=N;k+=p)M[k]=1;
 if(p<5)continue;A.push(p);if(A.length<6)continue;
 const [a,b,c,d,e,f]=A;A.shift();if(a>T)break;tot++;
 let g=b-a,h=c-b,i=d-c,j=e-d,k=f-e,x=a4(h,i,j,k)-a4(g,h,i,j);
 if(!x)continue;strict++;
 let l=g*(b+a),m=h*(c+b),n=i*(d+c),o=j*(e+d),q=k*(f+e),y=a4(m,n,o,q)-a4(l,m,n,o);
 if(Math.sign(x)!==Math.sign(y))bad.push([a,b,c,d,e,f,x,y]);
}
return {T,N,tot,strict,bad};
}
const r=census();
if(r.tot!==2720825||r.strict!==2351358||
 JSON.stringify(r.bad)!=='[[13,17,19,23,29,31,2,0]]')throw Error(JSON.stringify(r));
```

The general mechanism is that finite comparison failures at one depth need not survive the next comparison: a fold compares two whole neighboring descendants, not just the previous exceptional switch. The finite gap bound is essential to the claimed extent of this census.

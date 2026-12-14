# Subdivided stars at square-sum height below (7.239+o(1)) r²

Let r be the number of rays. The exact one-subdivision of the r-leaf star embeds as an **induced** positive-integer square-sum graph with the center fixed at 2 and largest label at most
```
((15015/5581)²+o(1)) r²  ≈  (7.238134+o(1)) r².
```
The quadratic order is necessary: in a bank of height H with center c, the r distinct incident square roots are between √(c+1) and √(c+H). If the smallest root used is t₀≥2, then c≤t₀²−1 and H≥(t₀+r−1)²−c≥r²+2r−2. The constant above is an upper bound, not an optimum. This specializes the [bipartite one-subdivision bank](https://github.com/eliottcassidy2000/math/commit/d616add5c2390ae3100868bd484fe92df40547a7), whose asymptotic coefficient for a star is 16, and does not realize arbitrary graphs or remove the subdivision.

## A second root choice makes room for more ports

For an odd t≥3, give its port the value B_t=t²−2. Put the leaf at A_t=2qt+q²+2, where q=1 or 3. Then B_t+2=t² and B_t+A_t=(t+q)². All ports are 3 modulo four, all leaves are 1 modulo four, and leaves are nonadjacent to the center. It remains to stop stray leaf–port contacts. For any such contact, the root of B_v+A_t is even and larger than v, hence v+g with g positive odd. The necessary and sufficient condition is
```
q(2t+q)=g(2v+g).
```

For a large integer M, start with every odd t in ( (M−4)/3, M ] and t≥3, initially with q=1. Also include every odd t in [M/5,(M−4)/3] (again t≥3), except those with t≡4 modulo 5, t≡4 modulo 7, t≡0 modulo 11, or t≡9 modulo 13. For each of these extra ports v, change the leaf for the high port t=3v+4 from q=1 to q=3. This is an injective assignment and all its targets already belong to the high set.

* If q=1, g=1 gives the intended port; g=3 would require t=3v+4. For a high v that is out of range, and for a retained low v the corresponding high t has q=3. For g≥5 the required leaf index is at least 5v+12>M.
* If q=3, its index t satisfies t≡1 modulo three and t≥3M/5+4. Then g=1 requires v=3t+4>M, and g=3 gives exactly its own port. The case g=9 is impossible because 3(2t+3) is not divisible by nine. The four exclusions on the low source of t rule out divisibility by g=5,7,11,13, respectively. For g≥15 the contact equation requires v≤(6M+9−225)/30<M/5. No extra port remains.
* The leaf families for q=1 and q=3 cannot collide: equating their labels would require the q=1 index to equal 3t+4>M for a high q=3 index t. Within each family labels are strictly increasing. The modulo-four guards and the distinguished value 2 ensure the remaining labels are distinct.

The high band has M/3+O(1) odd ports. The added band has M/15+O(1) odd candidates before the exclusions; the four independent prime guards retain a fraction (4/5)(6/7)(10/11)(12/13)=576/1001. This gives (5581/15015)M+O(1) rays. The maximum port is at most M²−2 and the leaves are O(M). Choose M=(15015/5581)r+O(1) and retain any r whole rays. In the [named-port dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/prime-scale-quadratic-subdivision.md), this is a case where a single short list of forbidden odd gaps replaces the large global prime.

## Exact test

```js

function bank(M){
 const base=[],low=[],special=new Set();
 for(let t=3;t<=M;t+=2){
  if(3*t+4>M)base.push(t);
  else if(5*t>=M&&t%5!==4&&t%7!==4&&t%11!==0&&t%13!==9){
   low.push(t);special.add(3*t+4);
  }
 }
 const keys=base.concat(low).sort((a,b)=>a-b);
 const V=[[2,-1,-1]];
 for(const t of keys){const q=special.has(t)?3:1,j=V.length;V.push([t*t-2,0,-1],[2*q*t+q*q+2,j,-1]);}
 return {N:keys.length,N0:base.length,N1:low.length,V};
}
const sizes=[...Array.from({length:70},(_,i)=>i+1),101,127,199,251,501,1001,2001];
let checks=0,ex;
for(const M of sizes){
 const {V,N,N0,N1}=bank(M);const seen=new Set();
 for(let i=0;i<V.length;i++){
  const [a,e]=V[i];if(a<=0||seen.has(a))throw Error("label");
  seen.add(a);
  for(let j=0;j<i;j++){
   const b=V[j][0],r=Math.floor(Math.sqrt(a+b));
   if((r*r===a+b)!==(j===e))throw Error(JSON.stringify({M,i,j,a,b}));
   checks++;
  }
 }
 if(M===2001)ex={M,N,N0,N1,max:Math.max(...seen)};
}

if(checks!==1532379||JSON.stringify(ex)!=='{"M":2001,"N":745,"N0":668,"N1":77,"max":4003999}')throw Error("fixture");
console.log({checks,ex});
```

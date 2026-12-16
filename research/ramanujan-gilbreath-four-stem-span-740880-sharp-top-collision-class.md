# Sharp four-stem span in the universal top-collision certificate class

The [four-stem construction](https://github.com/eliottcassidy2000/math/blob/fff6ca81a442f062418e0657a22cc4b6b97d5646/research/ramanujan-gilbreath-four-fixed-stems-span-740880.md) has maximum physical span 740,880. Within the **universal product-character top-collision test**, this maximum is sharp with at most four stems: span 740,879 requires at least five. This sharpens the tradeoff with the independently [optimized five-stem span 378,000](https://github.com/eliottcassidy2000/math/blob/5bf20f0443cfcaf158a75432d9e51b1cd709c083/research/gilbreath-five-short-fixed-dyadic-tiling-stems.md). It does not constrain alternative certificates for the same wheel minimum.

A certificate in this test uses a pair of named backward distances whose reduced ratio is supported on primes 2,3,5,7. With exponent vector (a,b,c,d), the two early flags satisfy b+c+d=0 and respectively a+2c+3d or a+3c+2d≡0 mod 4. For each of the six late matchings (j,k,l), the flag tests a+jb+kc+ld=0 and b+c+d even. Union the flags over all distance pairs of the same ratio. These are the uniform algebraic tests from the earlier banks. The proof does not replace them by a statement about all possible collision arguments.

For completeness, a bank below the proposed threshold has primitive span at most 370,440, since the physical gaps are even and the primitive pair (C,K) is coprime. Every reduced E_i/E_j has numerator and denominator at most that span. Also E_i/E_j<3/2 for i>j and 0<C<3K. Enumerate the finitely many coprime smooth ratios x/y in this range. For every i>j, solve
```
[(8+i)C + (40+floor(i/2))K] y =
[(8+j)C + (40+floor(j/2))K] x.
```
Retain the positive primitive ratios with first-hit inequality and C≡K nonzero mod 3. If a prime ≤23 fills the primitive stem, or if it divides K and the stem plus its unique compulsory full trace fills that wheel, the physical scale is divisible by that prime. Otherwise dilation by a unit cannot fix it. Even scales are required. These necessary factors give exactly the price charged by the search; ignoring any extra eligibility conditions could only make its lower bound weaker. The explicit bank attains the resulting price and handles the small target wheel cases.

For each eight-bit support mask keep only the cheapest stem. A shortest path through the 256 OR states fills all eight flags, minimizing cardinality at each candidate span. OR strictly increases the mask whenever the step matters, so forward integer order is valid. No finite search over wheel primes is used for the lower bound. The named-overlap row of the certificate is indispensable; compare the [half-return atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/unit-return-clocks-fill-at-the-largest-circular-gap.md).

```js
function bestBank(cap){
const G=[[0,2,3],[0,3,2],[1,0,3],[1,3,0],[2,0,1],[2,1,0]];
function factor(n){const V=[];for(let p of [2,3,5,7]){let a=0;while(n%p===0){n/=p;a++;}V.push(a);}return [n,V];}
function mask(C,K){
 let V=Array.from({length:8},(_,i)=>factor(8*(C+5*K)+(i+1)*C+Math.floor((i+1)/2)*K));
 let M=0, L=[];
 for(let i=0;i<8;i++)for(let j=0;j<i;j++)if(V[i][0]===V[j][0]){
  const [a,b,c,d]= V[i][1].map((u,l)=>u-V[j][1][l]);let t=0;
  if(b+c+d===0){
   if((a+2*c+3*d)%4===0)t|=1;
   if((a+3*c+2*d)%4===0)t|=2;
  }
  for(let z=0;z<6;z++){const [j,k,l]=G[z];if(a+j*b+k*c+l*d===0&&(b+c+d)%2===0)t|=1<<(z+2);}
  if(t){M|=t;L.push([i+1,j+1,t,[a,b,c,d]]);}
 }return [M,L];
}
function gcd(a,b){return b?gcd(b,a%b):a;}
const D=new Map(),T=[];function scaleFor(C,K){
 let X=[0];for(let i=0;i<16;i++)X.push(X.at(-1)+(i<8?(i%2?C:C+K):C+5*K));
 let S=2;
 for(let p of [5,7,11,13,17,19,23]){
  let U=new Set(X.map(x=>x%p));
  if(K%p===0)for(let i=1;i<=8;i++)U.add((X.at(-1)+i*C)%p);
  if(U.size===p)S*=p;
 }
 return S;
}


function smooth(n,i){if(i===4){T.push(n);return;}const p=[2,3,5,7][i];for(let x=n;x<=370440;x*=p)smooth(x,i+1);}
smooth(1,0);T.sort((a,b)=>a-b);
const used=new Set();
for(let idx=0;idx<T.length;idx++)for(let jdx=idx+1;jdx<T.length&&T[jdx]*2<T[idx]*3;jdx++){
 if(gcd(T[idx],T[jdx])!==1)continue;
 const x=T[jdx],y=T[idx];
 for(let i=2;i<=8;i++)for(let j=1;j<i;j++){
  let C=(40+Math.floor(i/2))*y-(40+Math.floor(j/2))*x, K=(8+j)*x-(8+i)*y;
  if(!K||!C||Math.sign(C)!==Math.sign(K))continue;C=Math.abs(C);K=Math.abs(K);if(C>=3*K)continue;
  let g=gcd(C,K);C/=g;K/=g;if(C%3!==K%3||K%3===0||16*C+44*K>370440)continue;
  let key=C+','+K;if(used.has(key))continue;used.add(key);
  let [m,L]=mask(C,K);if(!m)continue;const old=D.get(m);const S=scaleFor(C,K);if(S*(16*C+44*K)>cap)continue;if(!old||S*(16*C+44*K)<old[3]*(16*old[0]+44*old[1]))D.set(m,[C,K,L,S]);
 }
}
let best=Array(256).fill(null);best[0]=[];
for(let j=0;j<256;j++)if(best[j]!==null)for(const [m,w] of D){const v=j|m;if(v===j)continue;if(!best[v]||(best[v].length>best[j].length+1||(best[v].length===best[j].length+1&&Math.max(...best[v].map(a=>a[1][3]*(16*a[1][0]+44*a[1][1])))>Math.max(w[3]*(16*w[0]+44*w[1]),...best[j].map(a=>a[1][3]*(16*a[1][0]+44*a[1][1]))))))best[v]=[...best[j],[m,w]];}
return best[255];
}
if(bestBank(740879).length!==5||bestBank(740880).length!==4)throw Error("span boundary");
```

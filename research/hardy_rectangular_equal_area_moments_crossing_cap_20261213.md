# The second area moment removes one rectangular reliability reversal

Add one observable to equal-cut rectangular block masks: require equality of the sum of squared **block areas**. Then the sharp cap falls from k−2 to k−3 strict reversals for k≥3. Integer masks attain the lower cap even inside square outlines, with exactly k blocks and no common padding. In the four-block case, the smallest total kept area allowing a reversal under this extra moment match is **26**, with exactly two unordered pairs of area lists.

Use the [rectangular area-law and crossing-transfer model](https://github.com/eliottcassidy2000/math/commit/55f5054c82ff7a492955d6b2601b3b70f3bfb35c), and the [Mellin comparison](https://github.com/eliottcassidy2000/math/commit/524ac5a6695c8d3e007a9468226cd321ec88f34b). The observable here is Σ(u_i v_i)², not Σu_i² or Σv_i². This concerns the marked equilateral two-error rate only.

## Cap and matching construction

With k blocks and common first and second area moments, the area polynomial difference Q_x−Q_y has degree at most k−3. Its sign changes bound those of the log ratio and its Mellin transform on (2/3,1), by the Rolle argument in the rectangular source. The transfer through the reliability optimization then gives the cap.

For sharpness use rational areas x_j=8^j, 0≤j<k. Choose rational z_i∈(1/2,1) for k−3 prescribed disjoint exponent intervals via q_i=1+log_8 z_i. Let v_j be the coefficients of P(z)=(z−1)(z−8)∏_i(z−z_i). Thus Σv_j=Σx_jv_j=0. With μ=(Σx_j)/k and b=x−μ·1, put λ=t²||v||²/||b||² and set
 
    y(t) = μ·1 + ((1−λ)b+2tv)/(1+λ).

For rational t this is rational; for t small all entries are positive. It preserves both area moments exactly by v⊥1,b and has derivative 2v at zero. Therefore the first-order difference of the qth area moments is 2q P(8^(q−1)), with simple sign reversals at the desired phases. Taking a sufficiently small nonzero rational t preserves strict signs on test points around each chosen root. Clearing both denominators by a common scale gives integer areas and preserves the signs. As in the rectangular construction, use row widths 1 and column widths equal to the areas, or row widths S and column widths k times the areas for square outlines. The latter uniformly scales all areas by kS and preserves the matched moments.

## First four-block examples with matched area square sums

The minimizing area lists are
- (2,2,11,11) versus (1,4,8,13), common second moment 250;
- (3,3,9,11) versus (2,6,6,12), common second moment 220.

Each can be realized in an outer 4×26 rectangle with identical cut ranks. The minimum is for total kept area and four positive blocks, not for the shortest side or for a square outline.

For the enumeration, a four-block area polynomial difference has degree at most one. If it does not change sign on the positive ray, the curves do not reverse. If it does, dividing the Mellin transform by the crossing location raised to q makes it strictly monotone. Hence a strict reversal occurs exactly when the signs at q=2/3 and just below q=1 differ. Since D(1)=0, this is the same as equality of the two nonzero signs of D(2/3) and D′(1). The latter sign is an integer-product comparison, and the former uses certified cube roots. The replay checks all 396 matching pairs through area 26 and both stated winners.

```js
const B=10n**12n, cache=new Map();
function floorCube(x){
 if(!cache.has(x)){const z=BigInt(x)**2n*B**3n;let u=BigInt(x)*B+1n,l=0n;
  while(u-l>1n){let m=(u+l)>>1n;if(m**3n<=z)l=m;else u=m;}
  cache.set(x,l);
 } return cache.get(x);
}
const e3=L=>L.reduce((z,_,i)=>z+L.filter((_,j)=>i!==j).reduce((a,b)=>a*b,1),0);
const e4=L=>L.reduce((a,b)=>a*b,1);
const s=(x)=>x>0?1:x<0?-1:0;
let equal=0,candidates=0, hits=[];
for(let n=4;n<=26;n++){
 const bins=new Map();
 for(let a=1;4*a<=n;a++)for(let b=a;a+3*b<=n;b++)for(let c=b;a+b+2*c<=n;c++){
  const X=[a,b,c,n-a-b-c], q=X.reduce((z,k)=>z+k*k,0), old=bins.get(q)??[];
  for(const Y of old){
   equal++;
   const lin=e3(X)-e3(Y), con=e4(X)-e4(Y);
   if(lin*con>=0)continue;
   candidates++;
   const approx=L=>L.reduce((z,k)=>z+floorCube(k),0n);
   const mom=L=>L.reduce((z,k)=>z*BigInt(k)**BigInt(k),1n);
   const d=approx(X)-approx(Y),j=mom(X)-mom(Y);
   if(d>-4n&&d<4n)throw Error("unresolved q=2/3");
   if(j!==0n&&s(d)===s(j))hits.push([n,X,Y,q]);
  }
  old.push(X);bins.set(q,old);
 }
}
if(equal!==396||JSON.stringify(hits)!=="[[26,[2,2,11,11],[1,4,8,13],250],[26,[3,3,9,11],[2,6,6,12],220]]")throw Error("census");
console.log({equal,candidates,hits});
```

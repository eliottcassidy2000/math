# Two-sided sharp Poisson(2) hole bounds at every moment order

For a nonnegative integer occupancy C, prescribe the first n binomial moments of Poisson(2), E binom(C,j)=2^j/j!. The [all-order lower certificate](https://github.com/eliottcassidy2000/math/commit/f4b3bce33393e4a461a602b86f05c49c27264f13) gives the least possible zero mass. The same contact nodes also give the **sharp upper envelope**, with the parity reversed.

For d≥2 put
```
A_d = sum_(j=0)^(d−2) (−2)^j/j! − (−1)^d 2^(d−1)/[(d+1)(d−2)!].
```
With d even this is the maximum zero mass from d moments; with d odd it is the minimum. The same endpoint remains the supremum or infimum when one more moment is specified, but that endpoint is then not attained without a cap. Thus for n≥3 the lower endpoint uses the largest odd d≤n, and the upper endpoint the largest even d≤n. With n=1 the endpoints are 0 and 1 (upper not attained); with n=2 they are 0 and 1/3. Every interior mass is possible by mixing. Examples:

| Moments fixed | Sharp infimum | Sharp supremum |
|---:|---:|---:|
| 5 | 1/9 | 1/5 |
| 7 | 2/15 | 1/7 |
| 9 | 71/525 | 11/81 |

The endpoints lie on opposite sides of exp(−2). Each endpoint at its own order d has distance asymptotic to 2^d/(d+1)!, by the alternating exponential tail; the previous-order endpoint therefore dominates the interval width.

This complements the [record-repair stopping rule](https://github.com/eliottcassidy2000/math/commit/31d33206a496129bf297ebb0cf7f4c08794467f3) and the [distinct-visit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hofstadter-q-downward-variation-and-permanent-holes.md): even an exact occupancy interval describes the stopped histogram, not how many first visits will happen afterward. The finite-support enumeration below uses the usual [discrete moment linear program](https://www.sciencedirect.com/science/article/pii/0166218X9090068N) only as context; its exhaustion is given explicitly.

## One polynomial, two signs, and matching laws

Use nodes V={0,1,…,d−2,d,d+1}. Put G(x)=product_(v in V)(x−v) and D=product_(v in V, v>0)(−v)=(−1)^d(d−2)!d(d+1). The normalized polynomial P=G/(xD) equals 1 at zero. For even d all its positive roots are adjacent pairs so P is nonnegative on all positive integers. For odd d the singleton root at 1 reverses that inequality. Thus P is a majorant or a minorant of the indicator of zero respectively.

The matching law has w_(d+1)=2^d/(d+1)! and w_d=0 from the top two moments. Triangular inversion of the remaining binomial moments gives, for 0≤i≤d−2 and m=d−2−i,
```
w_i = (2^i/i!) [sum_(j=0)^m (−2)^j/j! − (−1)^m 2^(m+1)/((m+3)m!)].
```
In detail, subtract the contribution of d+1 from each moment and use w_i=sum_(j=i)^(d−2)(−1)^(j−i) binom(j,i) times the adjusted j-th binomial moment; the truncated alternating binomial sum from the removed atom equals (−1)^m binom(m+2,m). The bracket is nonnegative for both parities: at odd m=1 it is zero, at 3 it is positive, and farther out the odd Taylor sums are positive. At even m=0,2,4 it is 1/3,1/5,1/7; for even m≥6 it is >1/10 because the Taylor sum exceeds exp(−2)>1/8 and the correction is at most 128/(9·720). Thus all weights are legal. The zero weight is exactly A_d. This law agrees with P at all its support nodes.

At the next moment the raw deficit is 2^d, equivalently E[G(C)]=2^d under the prescribed d+1 moments. Any law keeping the previous optimum would have to live on V, whose unique weights were just computed, so cannot meet that extra moment. To approach the optimum, mix the matching law with a small amount of true Poisson(2), ensuring strictly positive contact-node weights. Add the missing expectation of G divided by G(R) at a large R; compensate the first d moments by subtracting that mass times the Lagrange weights at R on V. All node changes are O(1/R); take R large then the mixing fraction to zero.

## A real cap uses the formerly escaping moment

For integer cap K≥d+3 and the first d+1 moments, the same endpoint moves toward exp(−2) by
```
(d−1)·2^d / [K·(d+1)!].
```
Use P(x)(1−x/K), which retains the needed sign for integers up to K and subtracts E[G(C)]/(KD) from A_d. The law supported on V∪{K} adds w_K=2^d/G(K) and subtracts 2^d/((K−v)G′(v)) at each v∈V. Positivity of those adjustments is parity-independent: negative G′ makes weights grow; at d+1 the requirement is K−(d+1)≥2. For v=i≤d−2 with G′ positive, m=d−2−i is even, and the required K−i is at most 2 by the bracket estimates above (the first three values are 2,2,4/9). Hence the bound is sharp for either sign. With d even the shift is **downward**, an upper-end improvement; with d odd it is upward, the known lower-end improvement.

## Exact two-sided finite census, not a Poisson assumption

On the observed band [2^20,2^21) after 2^23 terms, the histogram has finite cap 12. The sharp moment bounds below use the **actual measured moments**, not Poisson moments. The observed value is 13.5255813599%.

| Measured moments | Minimum hole fraction | Maximum hole fraction |
|---:|---:|---:|
| 5 | 11.095454201% | 16.706690788% |
| 7 | 13.324975967% | 13.755289714% |
| 9 | 13.516496023% | 13.532009390% |
| 11 | 13.525507667% | 13.525605202% |
| 12 | 13.525581360% | 13.525581360% |

These are exact optima *given those measurements and that cap*. At nine moments the upper endpoint exceeds the observed zero mass by only about 0.00643 percentage points. This pins the finite stopped occupancy very closely, without estimating permanent holes. The cap is only observed at this finite horizon.

For reproducibility, a vertex of the linear program on {0,…,12} with moments through d has at most d+1 positive nodes. Extend any smaller support to d+1 nodes with zero weights; solve each such support by the Lagrange weight formula and retain nonnegative weights. Hence the following exact integer rational scan does not assume the existence of an empirical histogram with every support, or use a floating-point optimizer.

```js
function census(){
 const N=1<<23,B=1<<20,Q=new Int32Array(N+1),C=new Uint8Array(B);
 Q[1]=Q[2]=1;
 for(let n=3;n<=N;n++){
  const a=n-Q[n-1],b=n-Q[n-2];if(a<1||b<1||a>=n||b>=n)throw Error("address "+n);
  const v=Q[n]=Q[a]+Q[b];
  if(v>=B&&v<2*B)C[v-B]++;
 }
 const h=Array(13).fill(0);
 for(const x of C){if(x>12)throw Error("cap");h[x]++;}
 return h;
}
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a;};
function clean(a,b){if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return [a/g,b/g];}
const cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
function interval(hist,d){
 const K=hist.length-1,B=hist.reduce((a,b)=>a+BigInt(b),0n),a=[];
 let lo,hi,loV,hiV,count=0;
 function go(j){
  if(a.length===d+1){
   let w=[0n,1n];
   for(const x of a){
    let n=0n,D=1n;for(const y of a)if(y!==x)D*=BigInt(x-y);
    for(let t=0;t<=K;t++){let u=BigInt(hist[t]);for(const y of a)if(y!==x)u*=BigInt(t-y);n+=u;}
    if(n*D<0n)return;if(x===0)w=clean(n,B*D);
   }
   count++;if(!lo||cmp(w,lo)<0n){lo=w;loV=a.slice();}if(!hi||cmp(w,hi)>0n){hi=w;hiV=a.slice();}return;
  }
  for(let i=j;i<=K;i++){a.push(i);go(i+1);a.pop();}
 }
 go(0);
 return {d,lo:lo.join("/"),hi:hi.join("/"),loV,hiV,count,low:Number(lo[0])/Number(lo[1]),high:Number(hi[0])/Number(hi[1])};
}
const hist=census();
const out=[3,5,6,7,8,9,10,11,12].map(d=>interval(hist,d));
if(hist.join()!=="141826,284356,283703,189031,93984,38106,12629,3732,957,195,51,3,3")throw Error("histogram");
const expected=[[3,"0/1","10499663/37748736"],[5,"7329689/66060288","3503647/20971520"],[6,"658723/5242880","4192831/29360128"],[7,"279445/2097152","6761/49152"],[8,"7916985/58720256","8966065/66060288"],[9,"2125961/15728640","10216325/75497472"],[10,"6381821/47185920","48757/360448"],[11,"3120155/23068672","567305/4194304"],[12,"70913/524288","70913/524288"]];
if(JSON.stringify(out.map(y=>[y.d,y.lo,y.hi]))!==JSON.stringify(expected))throw Error("bounds");
```

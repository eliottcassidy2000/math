# The sharp all-larger-size balance threshold for two extra activations

A successful parity probe activates an odd number of ports in each of r positive-width layers. Take exactly k=r+2 active ports, and maximize the number of successful subsets over unordered width profiles of total size n. [Riemann's positive-density theorem](https://github.com/eliottcassidy2000/math/commit/9ff4856a0604aaa2ed881d78387594f361fdffb6) leaves a large gap between its sufficient bound and the last exceptions for this shell.

**Theorem.** For every r≥12, balance is the unique optimum for all n≥2r+9. At n=2r+8 a fixed unbalanced profile beats it by the exact factor 55/54. Thus the first n after which balance always wins is exactly 2r+9. For r=7,8,9,10,11, the exact last exceptions are 26,28,30,33,35 respectively (the last is a tie). Together with Riemann's r=3,…,6 census, this gives the eventual threshold for every r≥3.

## Turn a Krawtchouk sign into a quadratic certificate

For k=r+2, exactly one layer uses three ports and every other layer uses one. Let f(w)=(w−1)(w−2), and write S=Σ_i f(w_i). The count is (∏ w_i) S/6.

Let a and b be maximum and minimum widths with Δ=a−b≥2. Moving one port from a to b increases their product by δ=Δ−1 and decreases S by 2δ. After removing the positive common factor (product of the other widths)/6, the count change is
```
δ [S − 2(a−1)(b+1)].
```
Hence a non-improving extreme move requires
```
sum_other f(w_i) + (Δ−2)(Δ−3) <= 6b.
```
This bounds the entire profile rather than just the sign of one auxiliary polynomial.

If b≥3 and r≥12, the sum alone is at least 10(b−1)(b−2)>6b, so an extreme move always improves. If b=1 or 2, use f(w)≥2(w−2) on the other layers. The displayed inequality then gives n≤2r+4 for b=1 and n≤2r+9 for b=2, by maximizing the quadratic expression in integer Δ. In the latter case the bound reads n−2r ≤ Δ+6−(Δ−2)(Δ−3)/2, with its maximum nine only at Δ=3,4. At equality every other width is 2 or 3, the equality cases of f(w)≥2(w−2) for w≥2.

At n=2r+9 the only unbalanced profiles whose extreme move does not improve are therefore a 6 with five threes and all other widths 2, and a 5 with six threes and all other widths 2. Their extreme moves tie, first reaching the second profile and then reaching a 4 with seven threes. That last profile strictly improves by smoothing 4 and 2: S=20>18=2(4−1)(2+1). So no unbalanced profile can maximize even at the boundary.

At n=2r+8 compare the balanced profile (eight threes) to a 5 with five threes, all other widths in both profiles being 2. Their product ratio is 20/27 and their S ratio is 22/16, giving 55/54. This proves sharpness for the all-larger-size threshold without claiming this witness itself is optimal.

## Intermediate r and archive controls

For 7≤r≤11, b≥4 is again impossible in a non-improving move: even the other r−2 widths force too much f-cost. At b=3 the other widths start at 3 and each additional port costs at least four, so a non-improving move requires
```
n <= 3r+Δ + floor((18−(Δ−2)(Δ−3)−2(r−2))/4),
```
only when the numerator is nonnegative. Maximizing this and the two smaller-b bounds yields finite upper limits 26,29,31,34,36 on any exception. The replay exhausts every profile below those cutoffs and returns the exact last exceptions above.

- [The positive-density sign bound](https://github.com/eliottcassidy2000/math/commit/9ff4856a0604aaa2ed881d78387594f361fdffb6) suggested testing only the extreme pair; its general k result is distinct from this exact shell.
- [The sparse Hermite optimum](https://github.com/eliottcassidy2000/math/commit/868ebb9ab398867febb928f496b77783f61a8d2d) uses a different asymptotic, fixed activation count. Here k grows with r and two equality moves are needed at the sharp boundary.
- [The exact half-slice design](https://github.com/eliottcassidy2000/math/commit/9ef0defda0b0b9eaa7c5a0e6395b913235cfa535) gives mostly pairs and one reservoir in its own regime. The near-balanced widths in this shell follow from a quadratic count, not a generic concentration claim.

The finite replay checks the full intermediate census plus 60 boundary profiles of the (n,r) parameter space at r=7,…,18.

```js
console.log((() => {
function score(w){let p=1n,s=0n;for(const a of w){p*=BigInt(a);s+=BigInt((a-1)*(a-2));}return p*s;}
function* parts(n,r,l=1,sofar=[]){if(r===1){if(n>=l)yield [...sofar,n];return;}for(let x=l;r*x<=n;x++)yield*parts(n-x,r-1,x,[...sofar,x]);}
const B=(r,n)=>Array.from({length:r},(_,i)=>Math.floor((n+i)/r));
let sizes=0,checks=0;
for(let r=7;r<=18;r++)for(let x=8;x<=12;x++){
 const n=2*r+x, bal=score(B(r,n));let best=0n,multiplicity=0;
 for(const w of parts(n,r)){
  const S=score(w);if(S>best){best=S;multiplicity=1;}else if(S===best)multiplicity++;checks++;
 }
 if(r>=12&&(x===8?best<=bal:best!==bal||multiplicity!==1))throw Error([r,n,"optimum"]);
 sizes++;
}
let inequalities=0;
for(let b=1;b<=60;b++)for(let d=2;d<=60;d++){
 const f=(d-2)*(d-3);
 if(f>6*b)continue;
 if(b===1||b===2){
  const bound=d+(6*b-f)/2-(b===1?2:0);
  if(bound>(b===1?4:9))throw Error([b,d,"bound"]);
  if(bound===9&&b===2&&d!==3&&d!==4)throw Error("unlisted equality");
 }else if(10*(b-1)*(b-2)<=6*b)throw Error("case b>=3");
 inequalities++;
}
const S5=[5,...Array(5).fill(3),...Array(6).fill(2)];
const bal=B(12,32);
if(score(S5)*54n!==score(bal)*55n)throw Error("target ratio");
function medium(){
const out=[];for(let r=7;r<=11;r++){
 let bound=2*r+9;
 for(let d=2;d<=15;d++){const rem=18-(d-2)*(d-3)-2*(r-2);if(rem>=0)bound=Math.max(bound,3*r+d+Math.floor(rem/4));}
 let checks=0,last=null;
 for(let n=r+2;n<=bound;n++){
 let best=-1n,t=[];for(const w of parts(n,r)){const x=score(w);if(x>best){best=x;t=[w];}else if(x===best)t.push(w);checks++;}
 if(best!==score(B(r,n))||t.length>1)last=[n,t];
 }
 out.push([r,bound,last,checks]);
} return out;
}
const tail=medium();
if(tail.map(x=>x[2][0]).join()!=="26,28,30,33,35")throw Error("medium last exceptions");
return {sizes,checks,inequalities,tail};
})());
```

# Exact geometric and prime-wheel windows for two edited reset gaps

Read the [fastest reset valuations](https://github.com/eliottcassidy2000/math/commit/8b0bd7d0ea967b200395139f3e3346f298d8c52a), [third-span wheel](https://github.com/eliottcassidy2000/math/commit/6c49c02358965a18ef2fa05e34fad34391821423), and [finite odd wheel for arbitrary fixed tails](https://github.com/eliottcassidy2000/math/commit/870dcf363b983fb5df68b0da3d53bf1c07d72a16). Here the tail may grow with k, and there is an exact interval before doing the prime sieve.

At cap Q=2^k (k≥3), leave the first k−2 half-gaps unchanged and write the final two as (2+4u,z) with 0≤u≤k−3 and z an odd positive integer. The signature realizes the unique k-step midpoint driver **exactly when**
```
1 ≤ z ≤ 2k−1+2u(u+1).
```
Indeed, to its left the penultimate slot sees the constant 4 along the preceding diagonal. Thus the last slot is driven by b_t=max(2,2+4u−4t) for t=0,...,k−2, and the penultimate slot has already reached 2 at its designated reset time. Run the last-slot target 1 backward. The final k−1−u copies of midpoint 2 pull this back to all odds in [1,2(k−1−u)+1]. There are at least two such copies. When an odd interval [1,H] is pulled back by even midpoint b with H≥b−1, the inverse is exactly the odd interval [1,H+b]. The first larger backward midpoint is 6 and H≥5. Each later midpoint goes up by 4 while H grows by at least 6, so there is no gap at any stage. The total of all midpoints is 2(k−1)+2u(u+1). For the excluded edge u=k−2 the first interval merge need not pass, and we make no interval claim there.

## The exact two-slot wheel

Relative to the virtual center (first prime +2Q) the unchanged offsets are the negatives of k−1 consecutive powers of two. The changed offsets are U=8u−4 and V=U+2z. An odd prime q can veto only if q≤k+1 and one of U,V is zero mod q. If 2 is not primitive mod q, the unchanged residues have size at most (q−1)/2; one additional nonzero changed offset cannot cover q−1 units for q≥5 (and 2 is primitive mod 3). Thus among q≤k, a veto occurs **exactly** when 2 is primitive and q divides U or V. If q=k+1 is prime and 2 is primitive, a veto requires one changed offset to give zero and the other to give the unique missing nonzero residue of the first k−1 points. No wheel approximation is involved.

In particular an unbounded family of nontrivial edited tails is obtained for j≥1 by taking u=(7^j+1)/2 and z=5·7^j, with any k large enough for the geometric conditions. Its two offsets are 4·7^j and 2·7^(j+1), so 7 is the only possible odd veto, and 2 has order 3 there, not 6. This gives admissible tails with arbitrarily large changes, not a theorem that primes realize all of them or transport them to the fixed wall.

Replay: 30,728 geometric folds and 215,095 local wheel comparisons, through k=25.

```js
function ord2(q){let t=1,e=0;do{t=t*2%q;e++;}while(t!==1);return e;}
const prime=q=>q>=2&&Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).every(d=>q%d);
let folds=0,wheel=0;
for(let k=3;k<=25;k++){
 for(let u=0;u<=k-3;u++){
  const Z=2*k-1+2*u*(u+1),U=8*u-4;
  for(let z=1;z<=Z+4;z+=2){
   let y=z;
   for(let t=0;t<=k-2;t++)y=Math.abs(y-Math.max(2,2+4*u-4*t));
   if((y===1)!==(z<=Z))throw Error([k,u,z,Z,y]);folds++;
   if(z>Z)continue;
   const V=U+2*z;
   for(let p=3;p<=k+1;p+=2)if(prime(p)){
    const old=new Set(Array.from({length:k-1},(_,i)=>(p-2**(k+1-i)%p)%p)),a=(U%p+p)%p,b=(V%p+p)%p;
    const actual=new Set([...old,a,b]).size===p;
    const bad=ord2(p)===p-1&&((p<=k&&(a===0||b===0))||(p===k+1&&((a===0&&b&&!old.has(b))||(b===0&&a&&!old.has(a)))));
    if(actual!==!!bad)throw Error([k,u,z,p,actual,bad]);wheel++;
   }
  }
 }
}
console.log({folds,wheel});
```

# A one-flank primorial screen for the unique Gilbreath completion

This combines the [sharp terminal-height cutoff for unique completion](https://github.com/eliottcassidy2000/math/blob/0e58acda8eeaf408d38e0a9072b458727010740b/research/gilbreath_ordered_collar_sharp_unique_prime_completion_20261215.md) with the [two-sided loss sign](https://github.com/eliottcassidy2000/math/blob/b383bdc36c0348e7ced24c61b4dfb150d58239a7/research/gilbreath_two_maximal_panel_exits_loss_parity_at_meeting_20261215.md). It rules out many zero meetings without knowing the right-hand neighboring prime or whether the core is maximal.

Let consecutive odd primes P_1,…,P_m all equal a modulo Q=2M, with a a unit. Let P_- be their actual preceding prime, p_- its address, and propagate the left collar to its terminal height z. Count its strict losses with parity b. If z is above the sharp uniqueness threshold of the right list, the next prime required for a zero is P*=P_m+2(z+T_R), where T_R is the sum of the right drivers. As all drivers are multiples of M and a loss reverses the residue,
```
P* ≡ a + (−1)^b(a−P_-)  mod Q.
```
Thus an even number of losses sends the left residue to its reflection 2a−P_-; an odd number copies it. This is a test of the actual unique candidate, not an assumption on the physical right exit. If the reflected residue is divisible by an odd prime ℓ|Q, and P_m>ℓ, the candidate is composite (strictly bigger than P_m). In particular on a mod-six core, **one** opposite-class flank and even left loss parity are enough to forbid zero in the uniqueness regime. No condition on the right flank is needed. For example the actual primes 1327, 1361, 1367, 1373 give core (1361,1367) and a right neighbor still in that core's class. The left collar gives z=14, the right threshold is 3, and the required prime 1401 is composite. This is a nonmaximal panel.

## The wheel budget

For Q twice the product of the odd primes up to y, fix the core class a and suppose P_->y. In the even-loss case, among all left unit classes modulo Q, precisely
```
product_(3≤ℓ≤y prime) (ℓ−2)/(ℓ−1)
```
pass the compositeness screen, independently of the class a. At each ℓ, the unit 2a is the sole forbidden class for the predecessor, and the CRT multiplies the counts. The survival fraction is ≤2/(Σ_(1≤j≤floor(y)) 1/j): each local factor is ≤1−1/ℓ, and expanding the reciprocal Euler product up to y includes every term 1/j with j≤y. In the odd-loss case every unit class passes. For prime 3 specifically, the only even-loss class that passes is P_-≡a mod 3. The screen can be applied at growing y on the [two-scale guarded cores](https://github.com/eliottcassidy2000/math/blob/95fbac8995b894d35d460f9c14c50d19bc362597/research/gilbreath_prime_collar_rankin_two_scale_decoupling_20261215.md), since those cores have two wins and allow polylogarithmically growing Q at their inner scale D. **This is only an admissible-residue fraction**, not a density of actual preceding primes after the CRT conditioning. In particular we do not assume those dynamic neighbors are equidistributed. The arithmetic gap is now to bound the proportion of eligible panels whose *actual* left neighbor falls in the surviving set.

## Actual consecutive-prime checks

Below two million, take all same-class intervals of 2 to 18 consecutive primes (starting with primes >11 and with both physical neighbors available). Restrict to panels that pass the sharp uniqueness threshold. For Q=6, the screen rules out 9,692 of 16,889 eligible panels, including 3,740 nonmaximal ones; there were 192 zero meetings among all eligible panels and none in the rejected set. For Q=12, it rules out 1,309 of 2,339, including 180 nonmaximal ones. The Q=30 sample has only 23 eligible panels, and Q=210 has none in this sample. These are finite counts with overlapping cores, not probability estimates or a result on the anchored wall.

```js
const cap=2000000, sieve=new Uint8Array(cap+1), p=[];
for(let x=2;x<=cap;x++){if(sieve[x])continue;if(x>11)p.push(x);for(let j=x*x;j<=cap;j+=x)sieve[j]=1;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function meet(a,b,w){let l=a,r=b,n=0,R=[];
 while(w.length){let d=w[0],e=w.at(-1);if(l<d)n++;l=Math.abs(l-d);r=Math.abs(r-e);R.push(e);w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}
 let t=0,U=0;for(let i=R.length-1;i>=0;i--){U=Math.max(U,R[i]-t);t+=R[i];}
 return [l,r,n,U,t];
}
const results=[];
for(const Q of [6,12,30,210]){
 let eligible=0,rejected=0,nonmax=0,odd=0,zeros=0,example;
 for(let i=1;i+2<p.length;i++){
  for(let j=i+1;j+1<p.length&&j<i+18&&p[j]%Q===p[i]%Q;j++){
   const w=p.slice(i+1,j+1).map((x,k)=>(x-p[i+k])/2);
   const [l,r,n,U,t]=meet((p[i]-p[i-1])/2,(p[j+1]-p[j])/2,w);
   if(l<=U)continue;
   eligible++;
   const C=p[j]+2*(l+t),M=Q/2;
   const mark=n%2 ? p[i-1] : 2*p[i]-p[i-1];
   if((C-mark)%Q)throw Error("candidate residue");
   if(n%2)odd++;
   if(gcd(((mark%Q)+Q)%Q,M)>1){rejected++;
      if(p[j+1]%Q===p[i]%Q||p[i-1]%Q===p[i]%Q){nonmax++;if(!example)example=[p[i-1],...p.slice(i,j+2),C];}
      if(l===r) throw Error("zero with composite candidate");}
   if(l===r)zeros++;
  }
 }
 results.push({Q,eligible,rejected,nonmax,odd,zeros,example});
}
console.log(results);
```

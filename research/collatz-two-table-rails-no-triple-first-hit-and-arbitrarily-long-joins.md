# Two Collatz table rails: exact first-hit borders and arbitrarily long genuine joins before three odds

This continues the [literal two-rail construction](https://github.com/eliottcassidy2000/math/blob/c8e1b2f6e042d1a34b07556fa09a03e4b13b3a4b/research/collatz-two-table-rails-exact-overlap-and-delayed-seams.md) and the [cross-chart threefold wrap](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus_collatz_crossed_table_threefold_wrap_20261216.md). It needs no tournament hypothesis.

## The graph and literal squares

The node is (sign ε, magnitude n>0); its only outgoing arrow carries the multiplication square modulo 4n+ε, and points to n/2 for even n or 3n+ε for odd n on the same rail. Add the origin with the size-one square and a zero loop. Every positive odd square size is used once. The minus rail starts 1→2, 2→1, 3→8, 4→2, with labels 3,7,11,15. The known plus cycle at magnitudes 1,4,2 uses arc labels 5,17,9; those same nodes have opposite-chart views of sizes 3,15,7. The views can be drawn alongside the arrows but cannot be exclusive arc labels on the plus rail while the minus rail already owns them. The zero square shares the origin geometrically; there is no nonzero arrow into zero. This is neither uniqueness of the plus cycle nor a convergence claim.

Align the centered square coordinates and centered outputs. For any finite path or union of paths with a consecutive same-rail pair, let H=(minimum table size−1)/2. The maximal common literal cell set is exactly |ab|≤H inside [−H,H]². Indeed agreement forces the centered output to be in [−H,H]. The consecutive pair is coprime, so its product divides ab minus that output; the magnitude |ab|+H≤H²+H is smaller than that product. Thus the output must be ab itself. In the positive triangular wedge take 1≤a≤b and ab≤H; this is a divisor Ferrers boundary, not a modular quotient. Crossed-chart odd transitions do retain a whole modular quotient (the crossed successor order is three times the source order), as in the earlier result.

## First-hit boundary when OOO has not appeared

Use shortcut O(x)=(3x+ε)/2 and E(x)=x/2, with exact parity guards. Before three consecutive odds, parse complete runs as P=OOE, Q=OE, and leftover E's. This is a three-way unequal-width code, analogous to the [archived Zeckendorf 1,3,4 grammar](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/curried_ternary_addresses_euler_zeckendorf_collatz_20261209.md), not the same language. At a completed boundary with p copies of P, q copies of Q and u leftover E's, the multiplier is (9/8)^p(3/4)^q 2^(-u). At fixed q, the first coefficient drop lies across the Young-style boundary
```
u > p log₂(9/8) − q log₂(4/3).
```
An unfinished odd run only increases the multiplier, so the earliest coefficient crossing is seen at a completed boundary. This concerns the *ordered prefix counts*: having an endpoint across the boundary does not identify the first hit.

For pure pulses P,
```
P(x)+5ε = (9/8)(x+5ε).
```
Exactly h initial pulses are legal as a specified prefix iff x+5ε is divisible by 8^h. Their endpoint has x'+5ε divisible by 9^h, giving a literal two-ternary-digit landing guard per pulse. On the plus rail no positive seed has an infinite all-P prefix. On the minus rail x=5 is the one positive infinite all-P seed, with shortcut pulse 5→7→10→5. For a nonconstant pulse start x=8^h t−5ε with h≥1, t≥1, the first nonpulse block decides sharply as follows when legal:
- One extra E gives actual descent exactly for h≤5: test (2·8^h−9^h)t>5ε.
- One Q gives actual descent exactly for h≤2: test (4·8^h−3·9^h)t>6ε. Its legality gives t≡2 mod 4.

These thresholds follow by taking the exact carry across the border. The coefficients on the two sides of each transition have the indicated signs; the nearest positive cases already dominate the right-hand sides at the smallest legal t, and the nearest negative cases have magnitude larger than the negative right-hand sides. They do not say a single defect must occur soon enough, nor rule out more complicated no-triple itineraries.

## Genuine first joins after two long ascents

For **every h≥1 and each sign**, there are infinitely many pairs of starts whose paths both ascend through h pulses, never show OOO before meeting, then first join after both ascents **below both starting heights**. Take s=h+3. Choose r>s+3h+3 in the class determined by
```
(15−2^s) 2^r ≡ 5·2^(s+1) (mod 9^h).
```
This is a single exponent class: both sides' coefficients are units and 2 generates the units modulo 3^m (order 2·3^(m−1), from the order modulo 3 and v₃(2²−1)=1). Pick Y satisfying
```
2^(s+1) Y ≡ (2^s−15)ε (mod 3·9^h).
```
The two paths are P^h E^r and P^h E^s O, meeting at Y in shortcut time. Their respective pulse tops are 2^r Y and 2^s(2Y−ε)/3; both are congruent to −5ε mod 9^h by the two congruences, so their backwards pulse sources are positive integers for all sufficiently large Y. Specifically each source is (8/9)^h times its shifted top, then subtract 5ε. Both sources exceed 2Y for large Y. The second top cools to the odd predecessor (2Y−ε)/3, so the last shortcut O is legal. The final O is the only odd after that cooling.

There is no *identically forced* early meeting: before the final odd connector, the second path's shortcut states have affine coefficients in Y of 3-adic valuation ≤−1, whereas the first path's cooling states have valuation 0. In their two ascent charts the coefficients also have different 2-adic valuations: those on the first are at least r−2 and those on the second are at most s+1+3h (including the intervening unhalved odd state gives the same upper bound). The same inequality separates the first ascent from the second cooling. Thus every earlier cross-equality between the two finite affine lists can hold at at most one Y. Exclude these finitely many values. In the **ordinary table graph** the actual first meeting is at **2Y**, which the second path reaches on the unhalved last odd arrow; after one common even arrow they reach the shortcut meeting Y. This distinction prevents mistaking the representation's extra halving for a new join.

An exact mod-3 seam marks that join. The last two distinct source tables have sizes 16Y+ε (predecessor 4Y) and (8Y−ε)/3 (odd predecessor). Their gcd divides 3 because subtracting six times the second from the first gives 3ε. The first is divisible by 3; the second is divisible by 3 iff s is odd, since 2^s times its magnitude is −5ε mod 9. Thus the gcd is **1 for even s and 3 for odd s**. Both tables remain coprime to the actual meeting table 8Y+ε. The common divisor-Ferrers patch remains available even where the quotient is trivial.

Examples: for h=1 on the plus rail the starts 80,099 and 99 first meet at 22 in the ordinary graph (Y=11 in shortcut time). For h=2 on that rail, the starts 530,242,875 and 1,339 first meet at 160, with a genuine common mod-3 read of their predecessor tables. At h=3 the first cooling has 457 halves. These are designed infinite families of valid joins below both sources, not a covering of all starts.

## Exact replay for the examples and both rails

```js

const mod=(a,m)=>(a%m+m)%m;
const pw=(a,e,m)=>{let b=1n;for(;e>0n;e>>=1n,a=a*a%m)if(e&1n)b=b*a%m;return b;};
function setup(h,s,e){
 const M=9n**BigInt(h), target=mod(15n-pw(2n,BigInt(s),M),M);
 let r=s+3*h+4,z=pw(2n,BigInt(r),M),L=5n*pw(2n,BigInt(s+1),M)%M;
 while(target*z%M!==L){r++;z=2n*z%M;}
 const MMM=3n*M;
 let y=0n;while(mod(pw(2n,BigInt(s+1),MMM)*y+(15n-pw(2n,BigInt(s),MMM))*e,MMM))y++;
 return [r,y,MMM];
}
function certify(h,s,e){
 const [r,res,m]=setup(h,s,e),den=9n**BigInt(h),num=8n**BigInt(h);
 for(let y=res||m;;y+=m){
 const f=(1n<<BigInt(r))*y,pre=(2n*y-e)/3n,g=(1n<<BigInt(s))*pre;
 if((f+5n*e)%den||(g+5n*e)%den)throw "guard";
 const n1=num*(f+5n*e)/den-5n*e,n2=num*(g+5n*e)/den-5n*e;
 if(n1<=2n*y||n2<=2n*y)continue;
 const maps=(n,w,raw)=>{let states=[n],a=1n,b=1n,first=-1,odd=0;
  for(const [i,k] of [...w].entries()){
   if((n&1n)!==BigInt(k==="O"))throw "parity";
   if(k==="O"){n=3n*n+e;a*=3n;odd++;if(odd===3)throw "triple";if(raw)states.push(n);}
   else odd=0;
   n/=2n;b*=2n;
   if(n<states[0]&&first<0)first=i+1;
   states.push(n);
  }
  return {states,first};
 };
 const W1="OOE".repeat(h)+"E".repeat(r),W2="OOE".repeat(h)+"E".repeat(s)+"O";
 const A=maps(n1,W1,false),B=maps(n2,W2,false);
 const small=new Set(B.states.slice(0,-1).map(String));if(A.states.slice(0,-1).some(n=>small.has(String(n))))continue;
 const Ar=maps(n1,W1,true).states,Br=maps(n2,W2,true).states;
 if(A.states.at(-1)!==y||B.states.at(-1)!==y||Ar.at(-2)!==2n*y||Br.at(-2)!==2n*y)throw "join";
 const q=new Set(Br.slice(0,-2).map(String));if(Ar.slice(0,-2).some(n=>q.has(String(n))))continue;
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 if(gcd(16n*y+e,(8n*y-e)/3n)!==BigInt(s%2?3:1))throw "join quotient";
 return [h,s,Number(e),r,String(y),String(n1),String(n2),A.first,B.first];
 }
}

const expect=[[1,4,1,13,"11","80099","99",4,4],[1,4,-1,13,"16","116509","157",4,4],
 [2,5,1,23,"80","530242875","1339",7,7],[2,5,-1,23,"163","1080369861","2757",7,7]];
for(const x of expect)if(String(certify(x[0],x[1],BigInt(x[2])))!==String(x))throw x;
for(const h of [3,4])for(const e of [1n,-1n]){
 const x=certify(h,h+3,e);
 if(x[3]!==({3:457,4:1781})[h])throw x;
}
```

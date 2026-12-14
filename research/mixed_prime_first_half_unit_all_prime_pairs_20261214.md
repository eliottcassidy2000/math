# The first half-unit cost for every pair of sheet primes

For **every** pair of sheet primes p<q, the first nonintegral normalized minimum padded degree is p+q+1/2, with one discrepancy up to overall sign. No separation condition on the primes is needed. In fact, throughout the range of normalized cost <2q, one signed crossing test decides whether the degree is integral. This result concerns banks with exactly two sheets, not a bank with additional interacting sheets.

Start with the [fresh-sheet argument and separated-pair footprint](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md) and the [exact prefix norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). Normalize by H=2pq. The cost splits over prime-free blocks b. A high q-column (q-exponent at least 2) in b costs at least bq. Thus below 2q only b=1 may have such a column. Moreover q²>2q, so its index is exactly 2. All other blocks have binary q-axis and integral costs: a binary axis factors out, leaving the one-axis absolute-prefix norm.

## Why the q-column remains rigid up to 2q

Every entry in the high column is a multiple of q and the column sums to zero. Its absolute mass is therefore **an even multiple of q**, since positive and negative mass agree. This is the needed improvement over counting nonzero sites. The q-direction norm alone is at least half the absolute mass of that column in normalized units. Below 2q its absolute mass must consequently equal 2q: one q and one −q. Both entries are confined to p-levels 0 and 1 by divisibility. Orient the whole discrepancy to write this column as d=(q,−q,0,...).

Let u be the q-level-0 column, so level 1 is −u−d. Then Σu_i=0 and u_i is divisible by p^max(i−1,0). Put m=Σmax(u_i,0) and U_i=Σ_{k≤i}u_k, with U_{−1}=0. The q-direction cost is q+m, so m<q and in particular |u_i|<q. For i≥1 put E_i=|U_{i−1}|+|U_i|−|u_i|.

## Exact price and the crossing test

The b=1 cost, including sitewise padding, is
```
q + m + [E_1 + max(0,u_0+|U_1|−|u_1|) + 2 Σ_{i≥2} E_i]/4.
```
Indeed, in level 0 the p-prefix gives excess E_i over the q-prefix. Level 2 is already binary. In level 1 the vertical prefixes are those of −u−d, and the horizontal baseline is |u_i|+|d_i|. At row 0 there is no excess by the triangle inequality. At row 1 there is the displayed positive part, using |q+u_0|=q+u_0. Farther down, the cumulative contribution of d is zero and the excess again is E_i. Dividing the summed excess by four gives the formula. Conversely any finite column with the stated sums and divisibility gives a legal array, with this formula valid for m<q; retain just those whose total cost including other blocks is below 2q.

Each E_i is even. If u_0≥0, the two row-1 contributions agree and therefore cost an integer together. If u_0<0, the second contribution vanishes by the triangle inequality, while E_1/2=min(−u_0,max(0,−U_1)). Thus the total normalized cost is **nonintegral if and only if u_0<0 and min(−u_0,max(0,−U_1)) is odd**. Other blocks cannot affect this bit. In particular the entire deeper p-tail affects the integer part only.

For a fractional trade the p-axis cannot be binary, so u has a nonzero high entry and m≥p. The first possible cost is therefore q+p+1/2, which is strictly below 2q. At equality m=p and no other block can be occupied. There is one high p-entry, at index 2, of magnitude p, with the two lower entries of the opposite weak sign. The odd crossing condition rules out a negative high entry. Consequently U_1=−p and the exact excess is −u_0/2. Equality forces u_0=−1, giving the unique oriented array
```
 −1       1−q       q
 1−p      p+q−1    −q
  p       −p        0
```
and proving the claim. The known (2,3) footprint is the first instance, not an exception.

## Transfer checks and scope

- [Missed interaction](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction): the winning norm must be chosen at each site; summing directional costs first discards the half-unit. The [three-axis quarter witness](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md) shows that the two-sheet bit is not a universal denominator law.
- [Marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice): use balance in the quotient lattice before bounding support. Here the absolute lattice mass advances by two units, not one; the Newton/Smith setting is an analogy, not this norm.
- [Across-fold seams](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/cross-fold-seams): retain the paired signed prefixes instead of only the separate costs. The two cuts needed here are u_0 and U_1, not an automaton or prime-gap statement.

## A first bound in the three-sheet quarter window

For the bank {2,3,5}, there is no quarter (an odd numerator over four) below normalized cost 9. Thus the three-axis witness bounds the first quarter between 37/4 and 47/4.

To see the lower bound, assume cost <9. A prime-free block b≥2 cannot use a high 5-level. Such a block, or any block with an entirely binary axis, contributes only a half-integer or integer. A quarter therefore requires the b=1 block to use all three high directions. Its only possible high 5-level is exponent 2. Write its slices as u, −u−d, d. The 5-direction cost alone is (||u||₁+||d||₁)/4. The high slice d has absolute mass at least 20. It cannot contain a high exponent of p=2 or 3: on such a p-slice, divisibility by 5p and balance on the remaining axis give absolute mass at least 10p; balance in the p-direction doubles that bound for d, making the normalized cost at least 5p≥10. Hence u must contain both a high 2-row and a high 3-column.

In u, pick a high 3-column. If it has a nonzero high 2-entry, the entry is divisible by 6; cancellation first in that column and then on the other axis gives ||u||₁≥24. Otherwise the column is supported just at 2-levels 0,1, with absolute mass at least 6. The same two rows need at least 6 more mass outside that column, and the high 2-row has absolute mass at least 4 disjoint from both rows. Either way ||u||₁≥16. The 5-direction total is at least (20+16)/4=9, a contradiction. This bounds but does not locate the first quarter.
 
## Exact first quarter for the bank {2,3,5}: 45/4

The quarter witness at 47/4 is not first. The exact first quarter is **45/4**, with a unique footprint up to sign. In the same slice convention, orient
```
d = [[5,−5,0], [−5,5,0], [0,0,0], [0,0,0]],
u = [[−4,1,3], [2,1,−3], [2,−2,0], [0,0,0]].
```
The middle 5-slice is −u−d. The sitewise norm totals 90, divided by 8. This saves 60 base sites at H=120.

Here is why a small replay certifies absence below it. Work at cost ≤45/4; no block b≥2 can use a high 5-level because the smallest b>1 coprime to 30 is 7. A quarter must come from b=1 using all three high directions. The argument above banning a 3-high entry in d requires only cost <15 and still holds, so u has a high 3-column and ||u||₁/4≥3. Therefore ||d||₁/4≤33/4<10; the same lattice argument now excludes any 2-high entry in d. Thus d is a binary checkerboard of amplitude 5 up to sign, and ||u||₁≤25. In u, high 2-level e costs at least 2^(e−1) in ||u||₁/4 and high 3-level f costs at least 3^(f−1). So only levels 0,…,3 and 0,…,2 can occur, respectively. This proves completeness of the following finite enumeration: independently choose the first three rows from their full bounded zero-sum lists, determine the fourth by column sums, and test the divisibilities and the two high directions in u. The integer/half-integer costs of other blocks cannot repair a non-quarter or lower a quarter. At equality they all must vanish.

```js
const max=45/4, lim=4*(max-5), ds=[[5,-5,0],[-5,5,0],[0,0,0],[0,0,0]];
function opts(i){
 const g=2**Math.max(i-1,0), rows=[];
 for(let a=-Math.floor(lim/2);a<=lim/2;a++)for(let c=-Math.floor(lim/2);c<=lim/2;c++){
  if(a%g||c%(3*g))continue;
  const b=-a-c,L=Math.abs(a)+Math.abs(b)+Math.abs(c);
  if(L<=lim)rows.push([[a,b,c],L]);
 }return rows;
}
function cost(u){
 const A=u.map((r,i)=>r.map((x,j)=>[x,-x-ds[i][j],ds[i][j]]));
 let M=0;
 for(let i=0;i<4;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){
 const h=A[i][j][k];
 let a=0,b=0,c=0; for(let x=0;x<i;x++)a+=A[x][j][k];for(let x=0;x<j;x++)b+=A[i][x][k];for(let x=0;x<k;x++)c+=A[i][j][x];
 M+=Math.max(Math.abs(a)+Math.abs(a+h),Math.abs(b)+Math.abs(b+h),Math.abs(c)+Math.abs(c+h));
 }return M;
}
const vec=[opts(0),opts(1),opts(2)];
let seen=0,best=Infinity,W=[];
for(const [a,x] of vec[0])for(const [b,y] of vec[1])if(x+y<=lim)for(const [c,z] of vec[2])if(x+y+z<=lim){
 const d=a.map((v,j)=>-v-b[j]-c[j]);if(d.some((v,j)=>v%(j===2?12:4)))continue;
 const L=x+y+z+d.reduce((z,v)=>z+Math.abs(v),0);
 if(L>lim || ![c,d].some(t=>t.some(Boolean)) || ![a,b,c,d].some(row=>row[2]))continue;
 seen++;const val=cost([a,b,c,d]);if(val%4!==2)continue;
 if(val<best){best=val;W=[];}if(val===best)W.push([a,b,c,d]);
}

console.log({seen,best,W});
```

The replay checks 104 candidate arrays and returns minimum quarter numerator 90 in eighths, uniquely with the displayed orientation. This is a small exact finite classification with analytic reduction, not a claim about first quarters for other banks or higher denominators.
 
## Independent replay

Compare the formula and the integrality bit to the original sitewise norm on 1,426 columns across twelve pairs. This is a check, not the proof of the universal bound.

```js
const pairs=[[2,3],[2,5],[2,7],[2,11],[3,5],[3,7],[3,11],[5,7],[5,11],[7,11],[11,13],[17,19]];
let total=0;
for(const [p,q] of pairs){
 const m=[1,1]; for(let t=p;t<q;t*=p)m.push(t);
 let best=Infinity,nBest=0;
 const v=[];
 function loop(i,s){
  if(i<m.length){
   for(let k=-(q-1);k<q;k++)if(k%m[i]===0){v.push(k);loop(i+1,s+k);v.pop();}
   return;
  }
  if(s!==0)return;
  const mass=v.reduce((m,a)=>m+Math.max(a,0),0);if(mass>=q)return;
  const A=v.map((u,i)=>[u,-u-(i===0?q:i===1?-q:0),i===0?q:i===1?-q:0]);
  const pref=(i,j,byRow)=>{let a=0;for(let k=0;k<(byRow?j:i);k++)a+=byRow?A[i][k]:A[k][j];return Math.abs(a)+Math.abs(a+A[i][j]);};
  let raw=0; for(let i=0;i<A.length;i++)for(let j=0;j<3;j++)raw+=Math.max(pref(i,j,true),pref(i,j,false));
  const V=v[0]+v[1];
  let extra=Math.abs(v[0])+Math.abs(V)-Math.abs(v[1])+Math.max(0,v[0]+Math.abs(V)-Math.abs(v[1]));
  let last=V;for(let i=2;i<v.length;i++){const old=last;last+=v[i];extra+=2*(Math.abs(old)+Math.abs(last)-Math.abs(v[i]));}
  const bit=v[0]<0 && Math.min(-v[0],Math.max(0,-V))%2===1;
  if(raw!==4*(q+mass)+extra || (raw%4===2)!==bit)throw Error(JSON.stringify([p,q,v,raw,extra]));
  if(bit&&raw<8*q){if(raw<best){best=raw;nBest=1;}else if(raw===best)nBest++;}
  total++;
 }
 loop(0,0);
 if(best!==4*(p+q)+2 || nBest!==1)throw Error(JSON.stringify([p,q,best,nBest]));
}
console.log(total);
```
